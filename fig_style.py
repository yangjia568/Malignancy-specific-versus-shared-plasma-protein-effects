# 图件统一风格（v4，最小字号 6 pt）：Liberation Sans（Arial 等宽替代），7 pt 正文、8 pt 面板字母；单栏 89 mm、双栏 183 mm
#   输出 PDF（矢量，字体嵌入）+ 600 dpi TIFF（LZW）+ 300 dpi PNG（预览）
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import FixedLocator, NullLocator, FuncFormatter
import os
MM = 1 / 25.4
W1, W2 = 89 * MM, 183 * MM
V = '/home/user/ClawsGO/project-20261126-1/thyroid_mr/results/v2/'
F = '/home/user/ClawsGO/project-20261126-1/thyroid_mr/figures/v4/'
os.makedirs(F, exist_ok=True)
plt.rcParams.update({
    'font.family': 'Liberation Sans', 'font.size': 7, 'axes.titlesize': 7.5, 'axes.labelsize': 7,
    'xtick.labelsize': 6.5, 'ytick.labelsize': 6.5, 'legend.fontsize': 6.5, 'axes.linewidth': 0.6,
    'xtick.major.width': 0.6, 'ytick.major.width': 0.6, 'xtick.major.size': 2.5, 'ytick.major.size': 2.5,
    'axes.spines.top': False, 'axes.spines.right': False, 'pdf.fonttype': 42, 'ps.fonttype': 42,
    'legend.frameon': False, 'axes.titleweight': 'bold', 'axes.titlelocation': 'left', 'savefig.dpi': 300})
# 配色：结局与分类（色盲友好，Okabe–Ito 衍生）
C = {'thc': '#C8413B', 'bng': '#2C7BB6', 'cc': '#3A3A3A', 'fg': '#E69F00', 'grey': '#BDBDBD', 'light': '#EDEDED',
     'ukb': '#4477AA', 'dec': '#CC6677'}
CLS = {'ThC特异': ('ThC-specific', '#C8413B'), '共享-ThC更强': ('Shared, ThC-stronger', '#E69F00'),
       '共享': ('Shared', '#7B5EA7'), '共享-BNG更强': ('Shared, BNG-stronger', '#009E73'),
       'BNG特异': ('BNG-specific', '#2C7BB6'), '未定': ('Unclassified', '#8C8C8C')}
NM = {'KDELC2': 'ATM/KDELC2'}
def plab(ax, s, x=-0.12, y=1.04):
    ax.text(x, y, s, transform=ax.transAxes, fontsize=8.5, fontweight='bold', va='bottom', ha='left')
def logx(ax, ticks):
    ax.set_xscale('log'); ax.xaxis.set_major_locator(FixedLocator(ticks)); ax.xaxis.set_minor_locator(NullLocator())
    ax.xaxis.set_major_formatter(FuncFormatter(lambda v, _: f'{v:g}'))
def save(fig, name):
    fig.savefig(F + name + '.pdf'); fig.savefig(F + name + '.png', dpi=300)
    fig.savefig(F + name + '.tiff', dpi=600, pil_kwargs={'compression': 'tiff_lzw'})
    plt.close(fig); print('saved', name)
