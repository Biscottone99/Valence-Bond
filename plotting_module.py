import numpy as np
import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d import Axes3D
import numpy as np
import seaborn as sns
import matplotlib.path as mpath
import matplotlib.patches as mpatches
import math


def plot_soc_comparison(soc_mono, soc_tot, blocks=None, block_labels=None,
                        plot_zoom=False, zoom_x=(0, 20), zoom_y=(35, 50), zoom_title=r"Zoomed Block"):
    """
    Subroutine per l'analisi grafica completa del SOC Monoelettronico e Totale.
    Estrae le parti reali/immaginarie, disegna il pannello 2x2 con le graffe
    ed esegue l'eventuale zoom su blocchi specifici.

    Parametri:
    - soc_mono: Matrice complessa (numpy 2D array) del SOC monoelettronico.
    - soc_tot: Matrice complessa (numpy 2D array) del SOC totale.
    - blocks: Lista degli indici di divisione dei blocchi (es. [0, 20, 35, 50, 65, dim]).
    - block_labels: Etichette in LaTeX per i blocchi.
    - plot_zoom: Booleano. Se True, genera anche il grafico della sezione zoomata.
    """

    # ==========================================
    # HELPER FUNCTIONS (Annidate per portabilità)
    # ==========================================
    def draw_vertical_brace(ax, y1, y2, x_pos, depth=1.5, color='black', lw=1.5, label=''):
        ymid = (y1 + y2) / 2
        q = (y2 - y1) * 0.05
        if q > abs(depth): q = abs(depth)
        Path = mpath.Path
        verts = [(x_pos, y1), (x_pos + depth, y1), (x_pos + depth, y1 + q), (x_pos + depth, ymid - q),
                 (x_pos + depth, ymid), (x_pos + depth * 2, ymid), (x_pos + depth, ymid),
                 (x_pos + depth, ymid + q), (x_pos + depth, y2 - q), (x_pos + depth, y2), (x_pos, y2)]
        codes = [Path.MOVETO, Path.CURVE3, Path.CURVE3, Path.LINETO, Path.CURVE3, Path.CURVE3,
                 Path.CURVE3, Path.CURVE3, Path.LINETO, Path.CURVE3, Path.CURVE3]
        ax.add_patch(
            mpatches.PathPatch(mpath.Path(verts, codes), facecolor='none', edgecolor=color, lw=lw, clip_on=False))
        if label:
            align = 'right' if depth < 0 else 'left'
            ax.text(x_pos + depth * 2.5, ymid, label, ha=align, va='center', fontsize=16, clip_on=False)

    def draw_horizontal_brace(ax, x1, x2, y_pos, depth=1.5, color='black', lw=1.5, label=''):
        xmid = (x1 + x2) / 2
        q = (x2 - x1) * 0.05
        if q > abs(depth): q = abs(depth)
        Path = mpath.Path
        verts = [(x1, y_pos), (x1, y_pos + depth), (x1 + q, y_pos + depth), (xmid - q, y_pos + depth),
                 (xmid, y_pos + depth), (xmid, y_pos + depth * 2), (xmid, y_pos + depth),
                 (xmid + q, y_pos + depth), (x2 - q, y_pos + depth), (x2, y_pos + depth), (x2, y_pos)]
        codes = [Path.MOVETO, Path.CURVE3, Path.CURVE3, Path.LINETO, Path.CURVE3, Path.CURVE3,
                 Path.CURVE3, Path.CURVE3, Path.LINETO, Path.CURVE3, Path.CURVE3]
        ax.add_patch(
            mpatches.PathPatch(mpath.Path(verts, codes), facecolor='none', edgecolor=color, lw=lw, clip_on=False))
        if label:
            align = 'top' if depth > 0 else 'bottom'
            ax.text(xmid, y_pos + depth * 2.5, label, ha='center', va=align, fontsize=16, clip_on=False)

    def plot_dynamic_zoomed_blocks(matrices, x_range, y_range, subtitles, title):
        x_start, x_end = x_range
        y_start, y_end = y_range
        sub_mats = [m[y_start:y_end, x_start:x_end] for m in matrices]
        g_max = max([np.max(np.abs(sm)) for sm in sub_mats])
        cols = min(3, len(matrices))
        rows = math.ceil(len(matrices) / cols)

        fig_z, axs_z = plt.subplots(rows, cols, figsize=(7 * cols, 6 * rows))
        fig_z.subplots_adjust(wspace=0.3, hspace=0.4)
        fig_z.suptitle(title, fontsize=20, fontweight='bold', y=0.98)
        axs_z = np.atleast_1d(axs_z).flatten()

        for i, ax in enumerate(axs_z):
            if i < len(matrices):
                sns.heatmap(sub_mats[i], ax=ax, cmap='plasma', center=0, vmin=-g_max, vmax=g_max,
                            cbar_kws={'pad': 0.05, 'shrink': 0.9})
                ax.set_title(subtitles[i], fontsize=16, pad=10)
                x_step, y_step = max(1, (x_end - x_start) // 10), max(1, (y_end - y_start) // 10)
                ax.set_xticks(np.arange(0.5, x_end - x_start + 0.5, x_step))
                ax.set_xticklabels(np.arange(x_start, x_end, x_step), rotation=0)
                ax.set_yticks(np.arange(0.5, y_end - y_start + 0.5, y_step))
                ax.set_yticklabels(np.arange(y_start, y_end, y_step), rotation=0)
                ax.tick_params(axis='both', labelsize=12)
            else:
                ax.axis('off')
        plt.tight_layout(rect=[0, 0, 1, 0.95])
        plt.show()

    # ==========================================
    # ESECUZIONE PRINCIPALE (Pannello 2x2)
    # ==========================================
    # 1. Estrazione Re/Im
    mat_mono_real, mat_mono_imag = np.real(soc_mono), np.imag(soc_mono)
    mat_soc_real, mat_soc_imag = np.real(soc_tot), np.imag(soc_tot)
    dim = soc_mono.shape[0]

    # 2. Parametri dinamici di default
    if blocks is None:
        blocks = [0, 20, 35, 50, 65, dim]
    if block_labels is None:
        block_labels = [r'$S$', r'$T_{-1}$', r'$T_0$', r'$T_{+1}$', r'$Q$']

        # Calcolo dinamico griglia
    lines_solid = [blocks[1], blocks[-2]] if len(blocks) >= 2 else []
    lines_dashed = blocks[2:-2] if len(blocks) >= 4 else []
    data_matrices = [mat_mono_real, mat_mono_imag, mat_soc_real, mat_soc_imag]

    # 3. Setup Layout
    fig, axs = plt.subplots(2, 2, figsize=(18, 16))
    fig.subplots_adjust(left=0.12, right=0.95, bottom=0.1, top=0.88, wspace=0.35, hspace=0.4)
    fig.text(0.5, 0.94, "One-Electron SOC", ha='center', va='center', fontsize=20, fontweight='bold')
    fig.text(0.5, 0.48, "Total SOC", ha='center', va='center', fontsize=20, fontweight='bold')

    cmaps = ['viridis', 'plasma', 'viridis', 'plasma']
    subtitles = ['Real Part', 'Imaginary Part', 'Real Part', 'Imaginary Part']

    # 4. Generazione Heatmaps
    for i, ax in enumerate(axs.flat):
        sns.heatmap(data_matrices[i], ax=ax, cmap=cmaps[i], cbar=True, center=0, cbar_kws={'pad': 0.1, 'shrink': 0.8})
        ax.collections[0].colorbar.ax.tick_params(labelsize=14)
        ax.set_title(subtitles[i], fontsize=18, pad=15)

        # Griglia
        for line in lines_solid:
            ax.axhline(y=line, color='black', linewidth=2, linestyle='-');
            ax.axvline(x=line, color='black', linewidth=2, linestyle='-')
        for line in lines_dashed:
            ax.axhline(y=line, color='black', linewidth=1, linestyle='--');
            ax.axvline(x=line, color='black', linewidth=1, linestyle='--')

        ax.set(xticks=[], yticks=[])
        ax.tick_params(axis='both', labelsize=14, length=6, width=2)

        # Graffe
        for j in range(len(blocks) - 1):
            if (blocks[j + 1] - blocks[j]) >= 2:
                label_txt = block_labels[j] if j < len(block_labels) else ''
                draw_vertical_brace(ax, y1=blocks[j], y2=blocks[j + 1], x_pos=0, depth=-2, lw=1.5, label=label_txt)
                draw_horizontal_brace(ax, x1=blocks[j], x2=blocks[j + 1], y_pos=dim, depth=2, lw=1.5, label=label_txt)

    plt.show()

    # ==========================================
    # ZOOM (Opzionale)
    # ==========================================
    if plot_zoom:
        plot_dynamic_zoomed_blocks(
            matrices=(mat_mono_imag, mat_soc_imag),  # Passa automaticamente le parti immaginarie
            x_range=zoom_x, y_range=zoom_y,
            subtitles=['Imaginary part one-electron SOC', 'Imaginary part total SOC'],
            title=zoom_title
        )
def plot_heatmap_real(matrice, name):
    plt.imshow(matrice, cmap='viridis', origin='upper')
    plt.colorbar(label='Valore')
    plt.title(name)
    plt.xlim(0.5, matrice.shape[1] - 0.5)
    plt.ylim(matrice.shape[0] - 0.5, 0.5)  # inverti asse y per mantenere "origin='upper'"
    plt.xlabel('Colonna')
    plt.ylabel('Riga')
    plt.show()

def plot_heatmap_cplx(matrice, nome):
    fig, axes = plt.subplots(1, 2, figsize=(10, 4))
    A = np.real(matrice)
    B = np.imag(matrice)
    im1 = axes[0].imshow(A, cmap='viridis', origin='upper')
    axes[0].set_title("Real")
    plt.colorbar(im1, ax=axes[0], fraction=0.046, pad=0.04)

    # Seconda heatmap
    im2 = axes[1].imshow(B, cmap='plasma', origin='upper')
    axes[1].set_title("Imaginary")
    plt.colorbar(im2, ax=axes[1], fraction=0.046, pad=0.04)
    fig.suptitle(nome)
    # Layout ordinato
    plt.tight_layout()
    plt.show()
def plot_geom(coords, charges):
    """
    Visualizza sfere 3D colorate in base alla carica e collegate in sequenza.

    Parameters
    ----------
    coords : array-like, shape (N, 3)
        Coordinate cartesiane dei punti.
    charges : array-like, shape (N,)
        Valori di carica (usati per il colore).
    """
    coords = np.asarray(coords)
    charges = np.asarray(charges)
    n = len(charges)

    # Colori in base alla carica
    cmap = plt.cm.coolwarm
    norm = plt.Normalize(vmin=np.min(charges), vmax=np.max(charges))
    colors = cmap(norm(charges))

    # Figura 3D
    fig = plt.figure(figsize=(8, 7))
    ax = fig.add_subplot(111, projection='3d')

    # Sfere (scatter 3D)
    ax.scatter(coords[:, 0], coords[:, 1], coords[:, 2],
               s=800, c=colors, edgecolor='k', alpha=0.9)

    # Etichette (numero d’ordine dentro la sfera)
    for i, (x, y, z) in enumerate(coords):
        ax.text(x, y, z, str(i + 1), color='black',
                ha='center', va='center', fontsize=10, weight='bold')

    # Collega solo la sfera i con i+1
    for i in range(n - 1):
        x_line = [coords[i, 0], coords[i + 1, 0]]
        y_line = [coords[i, 1], coords[i + 1, 1]]
        z_line = [coords[i, 2], coords[i + 1, 2]]
        ax.plot(x_line, y_line, z_line, color='gray', linewidth=2)

    # Impostazioni grafiche
    ax.set_xlabel('X')
    ax.set_ylabel('Y')
    ax.set_zlabel('Z')
    ax.set_box_aspect([1, 1, 1])  # rapporti uguali
    plt.tight_layout()
    plt.show()

def plot_curve(x, y, name, xlabel, ylabel):
    """
    Plotta una curva 2D con etichette e titolo.

    Parameters
    ----------
    x : array-like
        Dati per l'asse x.
    y : array-like
        Dati per l'asse y.
    name : str
        Titolo del grafico.
    xlabel : str
        Etichetta dell'asse x.
    ylabel : str
        Etichetta dell'asse y.
    """
    plt.figure(figsize=(8, 6))
    plt.plot(x, y, linestyle='-', color='b', linewidth=3)
    plt.title(name)
    plt.xlabel(xlabel)
    plt.ylabel(ylabel)
    plt.grid(True)
    plt.tight_layout()
    plt.xlim(np.min(x), np.max(x))
    plt.show()
