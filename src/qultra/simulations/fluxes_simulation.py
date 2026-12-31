import numpy as np
from qutip import destroy, qeye, tensor, QobjEvo
from copy import deepcopy
import numbers

import qultra.constants as constants
from ..core import QCircuit
from ..components.junction import J
from ..components.inductor import L
from ..components.cpw_transmission_line import CPW
from ..components.cpw_coupler import CPW_coupler


# ---------------------------------------------------------------------------
# Utility
# ---------------------------------------------------------------------------

def _has_flux(phi_ext):
    """True se phi_ext (numero o lista) contiene almeno un valore diverso da zero."""
    if phi_ext is None:
        return False
    return bool(np.any(np.asarray(phi_ext, dtype=float) != 0))


def _phase_fixed_eigenvectors(circuit: QCircuit):
    """
    Autovettori delle tensioni di nodo (con il ground) con la fase globale fissata:
    la componente di modulo massimo viene resa reale e positiva.
    Tutti i segni (giunzioni, induttori, CPW) sono calcolati da questi vettori,
    cosi' sono consistenti tra loro all'interno di ogni modo.
    """
    vecs = []
    for v in circuit.eigenvectors():
        v = np.asarray(v, dtype=complex)
        v = v * np.exp(-1j * np.angle(v[np.argmax(np.abs(v))]))
        vecs.append(v)
    return vecs


def _find_indices(circuit: QCircuit):
    """Indici nella netlist di: tutte le giunzioni, induttori con flusso, CPW con flusso, coupler con flusso."""
    junction_index, inductor_index, cpw_index, coupler_index = [], [], [], []
    for i, comp in enumerate(circuit.netlist):
        if isinstance(comp, J):
            junction_index.append(i)
        elif isinstance(comp, L) and _has_flux(comp.phi_ext):
            inductor_index.append(i)
        elif isinstance(comp, CPW) and _has_flux(comp.phi_ext):
            if len(comp.phi_ext) != 2:
                raise ValueError("phi_ext of a CPW must be [phase at x=0 (node_plus), phase at x=l (node_minus)]")
            cpw_index.append(i)
        elif isinstance(comp, CPW_coupler) and _has_flux(comp.phi_ext):
            if len(comp.phi_ext) != 4:
                raise ValueError("phi_ext of a CPW_coupler must be [line 0 at x=0, line 0 at x=l, "
                                 "line 1 at x=0, line 1 at x=l] (same order as nodes)")
            coupler_index.append(i)
    return junction_index, inductor_index, cpw_index, coupler_index


# ---------------------------------------------------------------------------
# Matrici dei segni (lumped)
# ---------------------------------------------------------------------------

def _sign_matrix(circuit: QCircuit, index, vecs):
    """
    Segno del modo m sul ramo index[j]: sign(Re(V_plus - V_minus)) con fase fissata.
    Per un ramo induttivo V = j*omega*L*I, quindi e' anche il segno del flusso di ramo.
    """
    comp = circuit.netlist
    s = np.zeros((len(vecs), len(index)))
    for m, v in enumerate(vecs):
        for j, k in enumerate(index):
            V = v[comp[k].node_plus] - v[comp[k].node_minus]
            s[m, j] = 1.0 if V.real >= 0 else -1.0   # evita sign(0)=0
    return s


# ---------------------------------------------------------------------------
# EPR per induttori con flusso
# ---------------------------------------------------------------------------

def _inductor_epr(circuit: QCircuit, inductor_index, vecs, E_tot):
    """
    Energy participation ratio degli induttori con flusso esterno.
    Convenzione: E = 1/2 L |I|^2 (energia di picco), la stessa di total_inductive_energy().
    """
    lam = circuit.complex_frequencies()
    comp = circuit.netlist
    p = np.zeros((len(lam), len(inductor_index)))
    for m, z in enumerate(lam):
        v = vecs[m]
        for j, k in enumerate(inductor_index):
            current = comp[k].admittance(z) * (v[comp[k].node_plus] - v[comp[k].node_minus])
            p[m, j] = comp[k].L_value * abs(current)**2 / 2 / E_tot[m]
    return p


# ---------------------------------------------------------------------------
# Correnti di punto zero agli estremi delle CPW con flusso
# ---------------------------------------------------------------------------

def _cpw_zpf_currents(circuit: QCircuit, cpw_index, vecs, E_tot):
    """
    Correnti di punto zero con segno [A] agli estremi delle CPW.

    I0[m, j] : corrente in x = 0 (node_plus)
    Il[m, j] : corrente in x = l (node_minus)
    Verso positivo: da node_plus verso node_minus (convenzione di CPW.current).

    I_zpf = |I| * sqrt(hbar*omega / (4*E_tot)), con E_tot energia induttiva di picco
    (1/2 L|I|^2, CPW incluse). Il segno e' sign(Re(j*I)), coerente con sign(Re(V))
    usato per giunzioni e induttori (per un induttore j*omega*L*I = V).
    """
    lam = circuit.complex_frequencies()
    comp = circuit.netlist
    I0 = np.zeros((len(lam), len(cpw_index)))
    Il = np.zeros((len(lam), len(cpw_index)))
    for m, z in enumerate(lam):
        v = vecs[m]
        norm = np.sqrt(constants.hbar * z.imag / (4 * E_tot[m]))
        for j, k in enumerate(cpw_index):
            c = comp[k]
            for arr, x in ((I0, 0.0), (Il, c.l)):
                I = c.current(v[c.node_plus], v[c.node_minus], z, x)
                sign = 1.0 if (1j * I).real >= 0 else -1.0
                arr[m, j] = norm * abs(I) * sign
    return I0, Il


def _coupler_zpf_currents(circuit: QCircuit, coupler_index, vecs, E_tot):
    """
    Correnti di punto zero con segno [A] ai quattro estremi dei coupler con flusso.

    I[m, j, :] = [linea 0 in x=0, linea 0 in x=l, linea 1 in x=0, linea 1 in x=l]
    (stesso ordine di nodes e di phi_ext). Verso positivo: da x=0 verso x=l
    (convenzione di CPW_coupler.current). Normalizzazione e segno come per le CPW.
    """
    lam = circuit.complex_frequencies()
    comp = circuit.netlist
    I = np.zeros((len(lam), len(coupler_index), 4))
    for m, z in enumerate(lam):
        v = vecs[m]
        norm = np.sqrt(constants.hbar * z.imag / (4 * E_tot[m]))
        for j, k in enumerate(coupler_index):
            c = comp[k]
            V = [v[node] for node in c.nodes]
            I_0 = np.asarray(c.current(V, z, 0.0)).ravel()   # [linea 0, linea 1] in x=0
            I_l = np.asarray(c.current(V, z, c.l)).ravel()   # [linea 0, linea 1] in x=l
            for e, Ie in enumerate((I_0[0], I_l[0], I_0[1], I_l[1])):
                sign = 1.0 if (1j * Ie).real >= 0 else -1.0
                I[m, j, e] = norm * abs(Ie) * sign
    return I


# ---------------------------------------------------------------------------
# Hamiltoniana
# ---------------------------------------------------------------------------

def fluxes_hamiltonian(circuit: QCircuit, excitations):
    """
    Hamiltoniana [Hz] del circuito con flussi esterni.

    Convenzioni sui flussi esterni (fasi adimensionali 2*pi*Phi/Phi0, gia' moltiplicate per b):
      - L.phi_ext   : numero
      - J.phi_ext   : numero (entra come cos(phi/N + phi_ext))
      - CPW.phi_ext : [fase all'estremo x=0 (node_plus), fase all'estremo x=l (node_minus)]
      - CPW_coupler.phi_ext : [linea 0 in x=0, linea 0 in x=l, linea 1 in x=0, linea 1 in x=l]
                              (stesso ordine di nodes)
    """
    modes = circuit.mode_frequencies()  # GHz

    if isinstance(excitations, numbers.Number):
        number_of_excitations = [excitations for _ in range(len(modes))]
    elif isinstance(excitations, list):
        if len(excitations) != len(modes):
            raise ValueError("The length of the list of excitations must be equal to the number of modes")
        number_of_excitations = excitations
    else:
        raise ValueError("excitations must be a number or a list of numbers")

    comp = circuit.netlist
    junction_index, inductor_index, cpw_index, coupler_index = _find_indices(circuit)

    # quantita' calcolate una sola volta
    vecs = _phase_fixed_eigenvectors(circuit)
    E_tot = circuit.total_inductive_energy()

    scaling = (constants.phi0 / (2 * np.pi))**2 / constants.h   # [J/H -> Hz]: scaling/L = E_L in Hz
    scaling_cpw = (constants.phi0 / (2 * np.pi)) / constants.h  # Phi0/2pi * I [A] -> Hz

    # operatori di distruzione
    qeye_list = [qeye(n) for n in number_of_excitations]
    operators = []
    H_lin = 0
    for index, mode in enumerate(modes):
        a_to_tensor = deepcopy(qeye_list)
        a_to_tensor[index] = destroy(number_of_excitations[index])
        a = tensor(a_to_tensor)
        operators.append(a)
        H_lin += 1e9 * mode * a.dag() * a  # Hz

    # --- induttori con flusso: E_L * phi_ext * phi_L
    if inductor_index:
        p_inductor = _inductor_epr(circuit, inductor_index, vecs, E_tot)
        s_inductor = _sign_matrix(circuit, inductor_index, vecs)
        for j, k in enumerate(inductor_index):
            phi_inductor = 0
            for m, a in enumerate(operators):
                phi_inductor += s_inductor[m, j] * np.sqrt(
                    p_inductor[m, j] * modes[m] * 1e9 / (2 * comp[k].El())) * (a + a.dag())
            H_lin += (scaling / comp[k].L_value) * comp[k].phi_ext * phi_inductor

    # --- CPW con flusso: (Phi0/2pi) * phi_ext * I_zpf * (a + a^dag) a ciascun estremo
    if cpw_index:
        I0, Il = _cpw_zpf_currents(circuit, cpw_index, vecs, E_tot)
        for j, k in enumerate(cpw_index):
            phi_0, phi_l = comp[k].phi_ext
            for m, a in enumerate(operators):
                H_lin += scaling_cpw * (phi_0 * I0[m, j] + phi_l * Il[m, j]) * (a + a.dag())

    # --- coupler con flusso: stesso termine delle CPW ai quattro estremi
    if coupler_index:
        I_c = _coupler_zpf_currents(circuit, coupler_index, vecs, E_tot)
        for j, k in enumerate(coupler_index):
            phis = np.asarray(comp[k].phi_ext, dtype=float)
            for m, a in enumerate(operators):
                H_lin += scaling_cpw * float(phis @ I_c[m, j]) * (a + a.dag())

    if not junction_index:
        return 0.5 * (H_lin + H_lin.dag())  # elimina residui numerici non hermitiani

    # --- giunzioni
    _, p = circuit.run_epr()
    s = _sign_matrix(circuit, junction_index, vecs)

    phi = [0 * operators[0] for _ in junction_index]
    for j, k in enumerate(junction_index):
        for m, a in enumerate(operators):
            phi[j] += s[m, j] * np.sqrt(p[m, j] * modes[m] * 1e9 / (2 * comp[k].Ej())) * (a + a.dag())

    # parte non lineare: N^2 Ej cos(phi/N + phi_ext) + Ej phi^2/2 (sottrae il quadratico gia' in H_lin)
    H_nl = 0
    for j, k in enumerate(junction_index):
        Jc = comp[k]
        H_nl += Jc.N**2 * Jc.Ej() * (np.exp(1j * Jc.phi_ext) * (1j * phi[j] / Jc.N).expm()
                                     + np.exp(-1j * Jc.phi_ext) * (-1j * phi[j] / Jc.N).expm()) / 2
        H_nl += Jc.Ej() * phi[j]**2 / 2

    H_total = H_lin - H_nl
    return 0.5 * (H_total + H_total.dag())  # elimina residui numerici non hermitiani


# ---------------------------------------------------------------------------
# Hamiltoniana dipendente dal tempo
# ---------------------------------------------------------------------------

def _static_phi_ext(comp):
    """Flusso statico del componente (quello assegnato dall'utente, senza il contributo dei loop)."""
    return comp._phi_ext_static if hasattr(comp, "_phi_ext_static") else comp.phi_ext


def _as_array(phi, n):
    """phi_ext statico come array di lunghezza n ([] -> zeri)."""
    if np.isscalar(phi):
        return np.array([float(phi)])
    return np.zeros(n) if len(phi) == 0 else np.asarray(phi, dtype=float)


def _coefficient(values_or_funcs, weights, kind, tlist):
    """
    Coefficiente temporale di un termine: g(sum_e w_e * phi_e(t)) con g = identita', sin o cos - 1.
    Ogni phi_e puo' essere un array (campionato su tlist) o una funzione phi_e(t).
    Restituisce un array su tlist se tutti i flussi sono array, altrimenti una funzione di t.
    """
    g = {'lin': lambda x: x, 'sin': np.sin, 'cos': lambda x: np.cos(x) - 1.0}[kind]
    if all(not callable(f) for f in values_or_funcs):
        total = sum(w * np.asarray(f, dtype=float) for w, f in zip(weights, values_or_funcs))
        return g(total)

    def coeff(t):
        total = 0.0
        for w, f in zip(weights, values_or_funcs):
            if w == 0:
                continue
            total += w * (f(t) if callable(f) else np.interp(t, tlist, f))
        return g(total)
    return coeff


def time_dependent_hamiltonian(circuit: QCircuit, excitations, fluxes, tlist=None):
    """
    Hamiltoniana dipendente dal tempo nel gauge irrotazionale, pronta per i risolutori di QuTiP:

        H(t) = H0 + sum_e phi_e(t) H1_e + sum_J [ sin(d_J(t)) S_J + (cos(d_J(t)) - 1) C_J ]

    con d_J(t) = sum_e b_J^e phi_e(t), S_J = N^2 Ej sin(phi_J/N + phi_s), C_J = -N^2 Ej cos(phi_J/N + phi_s).
    H0 e' l'Hamiltoniana con i soli flussi statici. Il risultato e' esatto (nessuno sviluppo).

    Parameters
    ----------
    circuit : QCircuit
        Circuito con i loop (circuit.loops) che portano il flusso dipendente dal tempo.
    excitations : int or list of int
        Numero di livelli per modo.
    fluxes : list
        Un elemento per loop, nello stesso ordine di circuit.loops: un array di fasi
        2*pi*Phi(t)/Phi0 campionato su tlist, oppure una funzione phi(t) con t in secondi.
        Il valore loop.flux non viene usato.
    tlist : array, optional
        Tempi [s]; obbligatorio se almeno un flusso e' dato come array.

    Returns
    -------
    qutip.QobjEvo
        Hamiltoniana in rad/s (cioe' 2*pi * H[Hz]), con il tempo in secondi.
    """
    from .irrotational_gauge import irrotational_b_components

    loops = circuit.loops
    if not loops:
        raise ValueError("The circuit has no loops: define them with QCircuit(..., loops=[...])")
    if len(fluxes) != len(loops):
        raise ValueError(f"fluxes must have one element per loop ({len(loops)}), got {len(fluxes)}")
    if any(not callable(f) for f in fluxes):
        if tlist is None:
            raise ValueError("tlist is required when a flux is given as an array")
        tlist = np.asarray(tlist, dtype=float)
        for f in fluxes:
            if not callable(f) and len(f) != len(tlist):
                raise ValueError("each flux array must have the same length as tlist")

    modes = circuit.mode_frequencies()  # GHz
    if isinstance(excitations, numbers.Number):
        number_of_excitations = [excitations for _ in range(len(modes))]
    elif isinstance(excitations, list):
        if len(excitations) != len(modes):
            raise ValueError("The length of the list of excitations must be equal to the number of modes")
        number_of_excitations = excitations
    else:
        raise ValueError("excitations must be a number or a list of numbers")

    comp = circuit.netlist
    n_loops = len(loops)
    b = irrotational_b_components(comp, loops)

    # componenti che servono: tutte le giunzioni; L, CPW, coupler con flusso statico o b non nullo
    def needed(c):
        return _has_flux(_static_phi_ext(c)) or (c in b and np.any(b[c] != 0))
    junction_index = [i for i, c in enumerate(comp) if isinstance(c, J)]
    inductor_index = [i for i, c in enumerate(comp) if isinstance(c, L) and needed(c)]
    cpw_index = [i for i, c in enumerate(comp) if isinstance(c, CPW) and needed(c)]
    coupler_index = [i for i, c in enumerate(comp) if isinstance(c, CPW_coupler) and needed(c)]

    vecs = _phase_fixed_eigenvectors(circuit)
    E_tot = circuit.total_inductive_energy()
    scaling = (constants.phi0 / (2 * np.pi))**2 / constants.h
    scaling_cpw = (constants.phi0 / (2 * np.pi)) / constants.h

    qeye_list = [qeye(n) for n in number_of_excitations]
    operators = []
    H0 = 0
    for index, mode in enumerate(modes):
        a_to_tensor = deepcopy(qeye_list)
        a_to_tensor[index] = destroy(number_of_excitations[index])
        a = tensor(a_to_tensor)
        operators.append(a)
        H0 += 1e9 * mode * a.dag() * a
    zero = 0 * operators[0]

    # operatori lineari per unita' di phi_ext: lin[(k, estremo)] [Hz]
    lin = {}
    if inductor_index:
        p_ind = _inductor_epr(circuit, inductor_index, vecs, E_tot)
        s_ind = _sign_matrix(circuit, inductor_index, vecs)
        for j, k in enumerate(inductor_index):
            op = zero
            for m, a in enumerate(operators):
                op = op + s_ind[m, j] * np.sqrt(p_ind[m, j] * modes[m] * 1e9 / (2 * comp[k].El())) * (a + a.dag())
            lin[(k, 0)] = (scaling / comp[k].L_value) * op
    if cpw_index:
        I0, Il = _cpw_zpf_currents(circuit, cpw_index, vecs, E_tot)
        for j, k in enumerate(cpw_index):
            for e, I in enumerate((I0, Il)):
                lin[(k, e)] = sum(scaling_cpw * I[m, j] * (a + a.dag()) for m, a in enumerate(operators))
    if coupler_index:
        I_c = _coupler_zpf_currents(circuit, coupler_index, vecs, E_tot)
        for j, k in enumerate(coupler_index):
            for e in range(4):
                lin[(k, e)] = sum(scaling_cpw * I_c[m, j, e] * (a + a.dag()) for m, a in enumerate(operators))

    # parte lineare: statica in H0, dinamica in H1_e
    H1 = [zero for _ in range(n_loops)]
    for k in inductor_index + cpw_index + coupler_index:
        c = comp[k]
        n_ends = 1 if isinstance(c, L) else (2 if isinstance(c, CPW) else 4)
        static = _as_array(_static_phi_ext(c), n_ends)
        bk = b.get(c, np.zeros((n_loops,) if n_ends == 1 else (n_loops, n_ends)))
        bk = np.asarray(bk, dtype=float).reshape(n_loops, n_ends)
        for e in range(n_ends):
            H0 = H0 + static[e] * lin[(k, e)]
            for l in range(n_loops):
                if bk[l, e] != 0:
                    H1[l] = H1[l] + bk[l, e] * lin[(k, e)]

    # giunzioni
    junction_terms = []
    if junction_index:
        _, p = circuit.run_epr()
        s = _sign_matrix(circuit, junction_index, vecs)
        for j, k in enumerate(junction_index):
            Jc = comp[k]
            phi = zero
            for m, a in enumerate(operators):
                phi = phi + s[m, j] * np.sqrt(p[m, j] * modes[m] * 1e9 / (2 * Jc.Ej())) * (a + a.dag())
            phi_s = float(_static_phi_ext(Jc))
            eip = np.exp(1j * phi_s) * (1j * phi / Jc.N).expm()
            emp = np.exp(-1j * phi_s) * (-1j * phi / Jc.N).expm()
            C_J = -Jc.N**2 * Jc.Ej() * (eip + emp) / 2          # -N^2 Ej cos(x)
            S_J = Jc.N**2 * Jc.Ej() * (eip - emp) / 2j          #  N^2 Ej sin(x)
            H0 = H0 + C_J - Jc.Ej() * phi**2 / 2
            bJ = np.asarray(b.get(Jc, np.zeros(n_loops)), dtype=float)
            if np.any(bJ != 0):
                junction_terms.append((S_J, C_J, bJ))

    herm = lambda X: 0.5 * (X + X.dag())
    w = 2 * np.pi                                  # Hz -> rad/s
    terms = [w * herm(H0)]
    for l in range(n_loops):
        if H1[l].norm() > 0:
            weights = np.zeros(n_loops); weights[l] = 1.0
            terms.append([w * herm(H1[l]), _coefficient(fluxes, weights, 'lin', tlist)])
    for S_J, C_J, bJ in junction_terms:
        terms.append([w * herm(S_J), _coefficient(fluxes, bJ, 'sin', tlist)])
        terms.append([w * herm(C_J), _coefficient(fluxes, bJ, 'cos', tlist)])

    arrays = any(not callable(f) for f in fluxes)
    return QobjEvo(terms, tlist=tlist) if arrays else QobjEvo(terms)