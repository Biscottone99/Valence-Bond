import numpy as np
import sys
import os
from scipy.linalg import eigh
import plotting_module as plot

# Importiamo il tuo modulo con le funzioni fisiche
try:
    import module as mod
except ImportError:
    print("Errore: Assicurati di avere il file 'module.py' nella stessa cartella!")
    sys.exit(1)


def write_split_complex(filename_real, filename_imag, cmatrix):
    """
    Scrive la parte reale e la parte immaginaria di una matrice complessa
    in due file di testo separati.

    Parametri:
    - filename_real (str): Nome del file per la parte reale.
    - filename_imag (str): Nome del file per la parte immaginaria.
    - cmatrix (ndarray): La matrice complessa da salvare.
    """
    print(f"Salvataggio della matrice in corso...")

    # Assicuriamoci che l'input sia un array NumPy
    cmatrix = np.asarray(cmatrix)

    try:
        # np.savetxt gestisce automaticamente l'apertura, scrittura e chiusura del file.
        # fmt='%18.10e' forza la notazione scientifica con 10 cifre decimali
        # (l'equivalente esatto di ES18.10 in Fortran).
        np.savetxt(filename_real, cmatrix.real, fmt='%18.10e', delimiter='  ')
        np.savetxt(filename_imag, cmatrix.imag, fmt='%18.10e', delimiter='  ')

        print(f"Salvataggio completato con successo:")
        print(f" - Parte Reale salvata in: {filename_real}")
        print(f" - Parte Immaginaria salvata in: {filename_imag}")

    except Exception as e:
        print(f"ERRORE durante il salvataggio dei file: {e}")


def read_fragmented_basis():
    """
    Legge la base frammentata dai file generati dal programma Fortran originale.
    """
    if not os.path.exists('dim2.dat'):
        print("Errore: file 'dim2.dat' non trovato.")
        sys.exit(1)

    with open('dim2.dat', 'r') as f:
        lines = f.read().split()
        dim = int(lines[0])
        dimm2 = int(lines[1])
        dimm = int(lines[2])
        dimz = int(lines[3])
        dimp = int(lines[4])
        dimp2 = int(lines[5])

    def load_file(filename, size):
        if not os.path.exists(filename):
            print(f"Avviso: {filename} non trovato, verranno inseriti zeri.")
            return []
        with open(filename, 'r') as f:
            data = f.read().split()
            return [int(x) for x in data[:size]]

    print("Lettura della base dai file (basis-2.dat, basism.dat, basisz.dat, basisp.dat, basis2.dat)...")
    b_m2 = load_file('basis-2.dat', dimm2)
    b_m = load_file('basism.dat', dimm)
    b_z = load_file('basisz.dat', dimz)
    b_p = load_file('basisp.dat', dimp)
    b_p2 = load_file('basis2.dat', dimp2)

    # Concatenazione esatta come nel ciclo fortran
    basis_list = b_m2 + b_m + b_z + b_p + b_p2
    basis = np.array(basis_list, dtype=int)

    if len(basis) != dim:
        print(
            f"Attenzione: i blocchi letti ({len(basis)}) non coincidono con la dimensione ({dim}) dichiarata in dim2.dat!")

    return basis, dim


import numpy as np
import sys
import os


def read_eigenvectors(filename='vb_basis.txt', expected_dim=None):
    """
    Legge la matrice quadrata degli autovettori dal file testuale.
    Se expected_dim è fornito, esegue un controllo di sicurezza sulle dimensioni.
    """
    if not os.path.exists(filename):
        print(f"ERRORE CRITICO: Impossibile trovare il file '{filename}'.")
        print("Assicurati che il file esista e che il nome sia corretto.")
        sys.exit(1)

    print(f"Lettura della matrice degli autovettori da '{filename}' in corso...")

    try:
        # np.loadtxt legge automaticamente tutti i numeri ignorando la formattazione
        eigvecs = np.loadtxt(filename, dtype=float)

        # Verifica che sia una matrice 2D
        if eigvecs.ndim != 2:
            print(f"ERRORE: I dati nel file non formano una matrice 2D regolare. Forma letta: {eigvecs.shape}")
            sys.exit(1)

        # Controllo di sicurezza sulle dimensioni (se richieste)
        if expected_dim is not None:
            if eigvecs.shape != (expected_dim, expected_dim):
                print(f"ERRORE: La matrice letta è {eigvecs.shape[0]}x{eigvecs.shape[1]}, "
                      f"ma era attesa una matrice {expected_dim}x{expected_dim}.")
                sys.exit(1)

        print("Lettura degli autovettori completata con successo.")

        # Converte la matrice in complex16 (equivalente a complex*16 del Fortran)
        # nel caso in cui serva moltiplicarla con le matrici complesse di SOC
        return np.array(eigvecs, dtype=complex)

    except Exception as e:
        print(f"ERRORE CRITICO durante la lettura del file: {e}")
        sys.exit(1)


def calculate_sz_matrix(basis, nsiti):
    """Calcola la matrice diagonale Sz."""
    dim = len(basis)
    sz = np.zeros(dim)
    for i in range(dim):
        state = basis[i]
        sz_val = 0.0
        for j in range(nsiti):
            if state & (1 << (2 * j)):  # Elettrone Spin UP
                sz_val += 0.5
            if state & (1 << (2 * j + 1)):  # Elettrone Spin DOWN
                sz_val -= 0.5
        sz[i] = sz_val
    return np.diag(sz)


def main():
    imag = 1j
    me = 9.1093837015e-31
    gs = 2.00231930436256
    e = 1.602176634e-19
    e0 = 8.8541878128e-12
    cl = 299792458
    pf = ((gs * e ** 2) / (8 * np.pi * e0 * me * cl ** 2)) * 10.0e10
    check_flag = False
    # ================Initialize our system===================================================
    input = mod.read_input("input.inp", "output.txt")
    basis, sz, dimension = mod.generate_basis(input["nsiti"])
    coords = np.loadtxt('geom.dat')
    with open('output.txt', 'a') as f:
        f.write("\n")
        f.write('\nAtomic Coordinates:\n')
        for i in range(input["nsiti"]):
            f.write(f'Atom {i + 1}: x={coords[i, 0]:.6f} y={coords[i, 1]:.6f} z={coords[i, 2]:.6f}\n')
        f.write("\n")
    nso = 2 * input["nsiti"]
    hop_nsiti = mod.hopping_siti_matrix(coords, input["nsiti"], input["hop_flag"], input["length"], input["t"])
    with open('output.txt', 'a') as f:
        f.write('Hopping matrix between sites (eV):\n')
        for i in range(input["nsiti"]):
            for j in range(input["nsiti"]):
                f.write(f'{hop_nsiti[i, j]:.6f} ')
            f.write('\n')
        f.write('\n')
    # ================Generate Hamiltonian===================================================
    print(input["nz"])
    hamiltonian = np.zeros((dimension, dimension), dtype=complex)
    if input["PPPflag"] == 0:
        hamiltonian = mod.hubbard_diagonal(input["nsiti"], dimension, basis, input["esite"], input["u"])
    elif input["PPPflag"] == 1:
        hamiltonian = mod.ppp_diagonal(dimension, coords, input["nsiti"], input["esite"], input["u"], input["nz"],
                                       basis)
    hopping_so = mod.hopping_matrix(input["nsiti"], input["t"], input["length"], input["hop_flag"], coords)
    hopping = mod.tb_to_rs(dimension, nso, basis, hopping_so)

    hamiltonian -= hopping
    if input["mono_flag"] == 1:
        soc_mono = mod.compute_soc_mono(basis, coords, input["nsiti"], input["hop_flag"], input["length"], input["t"], input["nz"])
    else:
        soc_mono = np.zeros((dimension, dimension), dtype=complex)
    if input["bi_flag"] == 1:
        soo = mod.compute_soo(basis, coords, input["nsiti"], input["hop_flag"], input["length"], input["t"])
        sso = mod.compute_sso(basis, coords, input["nsiti"], input["hop_flag"], input["length"], input["t"])
    else:
        soo = np.zeros((dimension, dimension), dtype=complex)
        sso = np.zeros((dimension, dimension), dtype=complex)
    hamiltonian += (soc_mono + soo + sso)
    soc = soc_mono - soo - sso
    # =========================Generate some usefull operators================================
    sz, s2 = mod.spin_matrices(basis, nso)
    number_operator = np.zeros((dimension, dimension, nso), dtype=complex)
    for i in range(dimension):
        for j in range(nso):
            if mod.btest(basis[i], j):
                number_operator[i, i, j] = 1.0
    dipole_moment = np.zeros((dimension, dimension, 3), dtype=complex)
    for i in range(dimension):
        for j in range(0, nso - 2, 2):
            sito = j // 2
            for k in range(3):
                dipole_moment[i, i, k] += coords[sito, k] * (
                        input["nz"][sito] - (number_operator[i, i, j] + number_operator[i, i, j + 1]))

    # ========================Diagonalize Hamiltonian=========================================
    eigenvectors_vb_sorted = read_eigenvectors('vb_basis.dat', 70)
    mono_rot = (eigenvectors_vb_sorted.conj().T @ soc_mono @ eigenvectors_vb_sorted) / pf
    tot_rot = (eigenvectors_vb_sorted.conj().T @ soc @ eigenvectors_vb_sorted) / pf
    #  plot.generate_heatmap(mono_rot.real, mono_rot.imag, 'REAL', 'IMAG')
    #  plot.generate_heatmap(tot_rot.real, tot_rot.imag, 'REAL', 'IMAG')
    write_split_complex('1111-real.dat', '1111-imag.dat', mono_rot)


if __name__ == "__main__":
    main()