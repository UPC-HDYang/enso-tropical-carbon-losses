"""CEE Figs 1–9 as redrawn by the author on 2026-11-26 (redraw_main.py, SHA-256 77d9a373a5fbc5bc), run on the project instead of a
submission package. It restyles the figures of ms_figures.py and ms_schematic.py (same data) and draws Figs 2, 8 and 9 anew.
Figure specifications (26 November 2026): bold panel letters only, no titles inside the figures (the information of
a dropped title is kept as an axis or corner label where the panel needs it); PNG at 600 dpi (documents) and 1,200 dpi (hires/,
submission) plus vector PDF, with the project's file names.

Usage (from manuscript/scripts): python -B ms_redraw_main.py [--figures 1 2 ...]
Requires Python 3.12, NumPy, Matplotlib 3.11, Cartopy 0.26, Pillow, netCDF4 and SciPy (the nature-figures environment).
"""
import argparse
import sys
from functools import lru_cache
from pathlib import Path

import cartopy.crs as ccrs
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle
import numpy as np
from PIL import Image

HERE = Path(__file__).resolve().parent
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--output", type=Path, default=HERE.parent / "figures")
parser.add_argument("--figures", type=int, nargs="+", default=list(range(1,10)))
parser.add_argument("--dpi", type=int, default=600)
parser.add_argument("--dpi-hires", type=int, default=1200)
args = parser.parse_args()
(args.output / "hires").mkdir(parents=True, exist_ok=True)
sys.path.insert(0, str(HERE))
import ms_figures as old
import ms_schematic as schematic

INK, MUTED, GRID = "#202a30", "#53646b", "#dce3e5"
RED, DARKRED, PALE = "#bf4136", "#782435", "#f2b1a4"
BLUE, SKY, TEAL, AMBER = "#306598", "#7bb4cc", "#007d77", "#cb781e"
old.VERM, old.BLUE, old.SKY, old.GREEN, old.ORANGE = RED, BLUE, SKY, TEAL, AMBER
old.GRAY = MUTED
old.PCOL = dict(zip([k for k,_ in old.PROD_EN], ["#705296",BLUE,SKY,TEAL,"#bf851b",INK]))
old.ss.BLUE, old.ss.ORANGE, old.ss.BLUE_D = BLUE, AMBER, "#244b73"
old.ss.RED, old.ss.RED_D, old.ss.RED_L = RED, DARKRED, PALE
old.ss.GOLD = "#ebb13d"
W = 180 / 25.4
DIVERGE = LinearSegmentedColormap.from_list("blue_white_brick", ["#214a79","#679bbc","#bfd7e4","#f7f7f1","#efc3ac","#cc795e","#963d3c"])

def apply_style():
    plt.rcParams.update({"font.family":"Arial","font.size":7.3,"axes.labelsize":7.4,
        "axes.labelcolor":INK,"axes.edgecolor":"#88979b","axes.linewidth":.6,
        "axes.spines.top":False,"axes.spines.right":False,"text.color":INK,
        "xtick.labelsize":7.1,"ytick.labelsize":7.1,"xtick.color":MUTED,"ytick.color":MUTED,
        "xtick.major.size":2.7,"ytick.major.size":2.7,"xtick.major.width":.55,"ytick.major.width":.55,
        "xtick.major.pad":2,"ytick.major.pad":2,"xtick.minor.visible":False,"ytick.minor.visible":False,
        "legend.frameon":False,"legend.fontsize":6.5,"legend.borderpad":.2,"legend.handletextpad":.4,
        "legend.columnspacing":1.15,"axes.titlelocation":"left","axes.labelpad":3,
        "mathtext.fontset":"dejavusans","mathtext.default":"regular","pdf.fonttype":42,"ps.fonttype":42,
        "svg.fonttype":"none","figure.facecolor":"white","savefig.facecolor":"white"})
old.style = apply_style
old.letter = lambda *p, **kw: None

def heading(fig, x, y, letter, title):
    """bold panel letter only (no titles inside the figures); the author's title is kept here as a comment of the call"""
    fig.text(x,y,letter,va="baseline",ha="left",size=8,weight="bold",color=INK)

def corner(ax, s, x=.012, y=.975, **kw):
    """short descriptor inside the axes where the panel needs it (an event, a region or a product)"""
    ax.text(x,y,s,transform=ax.transAxes,va="top",ha="left",size=6.5,color=INK,zorder=8,**kw)

def grid(ax, axis="y"):
    ax.set_axisbelow(True)
    ax.grid(which="major",axis=axis,color=GRID,lw=.47,zorder=-1)
    ax.minorticks_off()

def legend(ax, **kwargs):
    handles, labels = ax.get_legend_handles_labels()
    return ax.legend(handles,labels,frameon=False,**kwargs)

def format_text(ax, floor=6.5):
    for t in (*ax.texts, *ax.get_xticklabels(), *ax.get_yticklabels()):
        if t.get_fontsize()<floor:
            t.set_fontsize(floor)

def align_letters(fig):
    """move each bold panel letter down to the top of its panel, closing the space the dropped titles took; letters of one row
    keep one height, and a letter is left alone where a panel reaches above it"""
    letters = sorted((t for t in fig.texts if t.get_text() in tuple("abcdefgh") and t.get_fontweight() in ("bold", 700)),
                     key=lambda t: -t.get_position()[1])
    if not letters:
        return
    fig.canvas.draw()
    r = fig.canvas.get_renderer()
    W, H = fig.bbox.width, fig.bbox.height
    boxes = [b for b in (ax.get_tightbbox(r) for ax in fig.axes if ax.get_visible()) if b is not None]
    top = {}
    for L in letters:
        x, y = L.get_position()
        right = min([t.get_position()[0] for t in letters if t is not L and abs(t.get_position()[1]-y) < .02
                     and t.get_position()[0] > x]+[1.01])
        col = [b for b in boxes if b.x1/W > x+.005 and b.x0/W < right]
        if any(b.y0/H < y < b.y1/H for b in col):
            continue
        below = [b.y1/H for b in col if b.y1/H <= y]
        if below:
            top[L] = max(below)
    rows = []
    for L in letters:
        if L in top:
            if rows and abs(rows[-1][0].get_position()[1]-L.get_position()[1]) < .02:
                rows[-1].append(L)
            else:
                rows.append([L])
    for row in rows:
        y = max(top[L] for L in row)
        for L in row:
            L.set_va("top"); L.set_y(y)

def crop_box(fig, pad_mm=1.5):
    """full 180 mm width; white space above and below the drawn content cropped (inches, for savefig)"""
    from matplotlib.transforms import Bbox
    fig.canvas.draw()
    r = fig.canvas.get_renderer()
    ext = [ax.get_tightbbox(r) for ax in fig.axes if ax.get_visible()]
    ext += [t.get_window_extent(r) for t in fig.texts if t.get_visible() and t.get_text().strip()]
    ext += [a.get_window_extent(r) for a in list(fig.legends)+list(fig.artists) if a.get_visible()]
    ext = [b for b in ext if b is not None and b.height > 0]
    dpi, (w, h) = fig.dpi, fig.get_size_inches()
    y0 = max(0, min(b.y0 for b in ext)/dpi-pad_mm/25.4)
    y1 = min(h, max(b.y1 for b in ext)/dpi+pad_mm/25.4)
    return Bbox([[0, y0], [w, y1]])

def write(fig, name):
    align_letters(fig)
    w = fig.get_size_inches()[0]*25.4
    assert w <= 180.05, (name, w)                                         # Nature width
    for t in fig.texts+[t for ax in fig.axes for t in ax.texts]:
        assert not (t.get_fontweight() in ("bold", 700) and t.get_fontsize() > 8.05), (name, t.get_text())   # no titles
    box = crop_box(fig)
    fig.savefig(args.output / name, dpi=args.dpi,facecolor="white",metadata={"Software":None},bbox_inches=box)
    fig.savefig(args.output / "hires" / name, dpi=args.dpi_hires,facecolor="white",metadata={"Software":None},bbox_inches=box)
    fig.savefig((args.output / name).with_suffix(".pdf"),dpi=420,metadata={"CreationDate":None,"Creator":"Python / Matplotlib"},
                bbox_inches=box)
    plt.close(fig)
    print(name,flush=True)

def finish(fig, name):
    n=int(name[3])
    axs=fig.axes
    for ax in axs:
        format_text(ax)
    if n==1:
        a,oni,b=axs
        fig.set_size_inches(W,5.45)
        a.set_position((.12,.71,.85,.185))
        oni.set_position((.12,.58,.85,.11))
        b.set_position((.22,.11,.75,.33))
        heading(fig,.025,.95,"a","Atmospheric growth and ENSO history")
        heading(fig,.025,.485,"b","Two-year carbon budget anomalies")
        for t in a.texts:
            if "1987" in t.get_text(): t.set_y(4.45)
        grid(a)
        grid(b,"x")
        b.set_xlabel("Two-year anomaly relative to the ENSO-neutral trend (PgC)")
        b.texts[-1].remove()
        legend(b,loc="upper center",bbox_to_anchor=(.39,-.20),ncol=5,fontsize=6.3,handlelength=1.0,columnspacing=.7)
    elif n==3:
        a,b=axs
        fig.set_size_inches(W,3.18)
        a.set_position((.085,.25,.55,.60))
        b.set_position((.735,.25,.235,.60))
        heading(fig,.018,.929,"a","Tropical land flux partitioning")
        heading(fig,.69,.929,"b","Equatorial Asia, 2015–16")
        grid(a);grid(b)
        a.set_ylabel("Tropical land, July–June anomaly (PgC)")
        b.set_ylabel("Equatorial Asia, 2015–16 (PgC)")
        l=a.get_legend()
        a.legend(l.legend_handles,[t.get_text() for t in l.texts],loc="upper left",bbox_to_anchor=(-.09,-.24),ncol=3,fontsize=6.6,handlelength=.9,columnspacing=.8)
        legend(b,loc="upper left",bbox_to_anchor=(-.12,-.24),ncol=2,fontsize=6.3,columnspacing=.65,handlelength=1)
        for t in a.texts:
            if "GFED" in t.get_text():t.set_fontsize(6.1)
    elif n==4:
        a,bar,b,c=axs
        fig.set_size_inches(W,4.98)
        a.set_position((.157,.625,.744,.216));bar.set_position((.917,.626,.016,.213))
        b.set_position((.091,.14,.368,.30));c.set_position((.59,.14,.378,.30))
        heading(fig,.018,.938,"a","Event climate anomalies")
        heading(fig,.018,.48,"b","Variance explained by climate")
        heading(fig,.516,.48,"c","Driver coefficients in Jena")
        a.images[0].set_cmap(DIVERGE)
        # Preserve the signed printed numbers, while the color direction follows the caption.
        for t in a.texts:
            xx,yy=t.get_position()
            if t.get_transform()==a.transData and 0<=yy<5:
                cm=a.images[0]
                rgb=cm.cmap(cm.norm(cm.get_array()[int(yy),int(xx)]))
                t.set_color("white" if sum(v*w for v,w in zip(rgb,(.21,.72,.07)))<.51 else INK)
        grid(b);grid(c)
        legend(b,loc="upper left",bbox_to_anchor=(-.08,-.245),ncol=3,fontsize=6.6)
        legend(c,loc="upper left",bbox_to_anchor=(-.07,-.245),ncol=4,fontsize=6.3,columnspacing=.6,handlelength=1)
        for series,k in zip(b.lines,("CT2026","CAMS_surface","Jena_r57_v2025")):
            series.set_color(old.PCOL[k])
        legend(b,loc="upper left",bbox_to_anchor=(-.08,-.245),ncol=3,fontsize=6.6)
        b.set_ylabel("Explained variance ($R^2$)")
        c.set_ylabel("Standardized coefficient")
        corner(c,"Jena CarboScope",x=.015,y=.985)
    elif n==5:
        a,b,c=axs
        fig.set_size_inches(W,4.83)
        a.set_position((.105,.64,.855,.232))
        b.set_position((.11,.12,.30,.31));c.set_position((.615,.12,.34,.31))
        heading(fig,.018,.94,"a","Observed growth, model fit and frozen forecast")
        heading(fig,.018,.485,"b","Observed and predicted growth")
        heading(fig,.534,.485,"c","2027 forecast distributions")
        for ax in axs:grid(ax)
        a.set_xlabel("")
        a.set_ylabel("CO$_2$ growth (ppm yr$^{-1}$)")
        a.legend(loc="upper center",bbox_to_anchor=(.5,-.13),ncol=3,fontsize=6.4)
        c.texts[-1].set_text("Box 80% · Whisker 95%\nDotted line: 2024 record")
        c.texts[-1].set_position((.02,.015));c.texts[-1].set_ha("left");c.texts[-1].set_fontsize(6.2)
        for t in b.texts:
            if t.get_text() in ("2016","2015","2023","1987"):
                t.xyann={"2015":(2,-12),"2016":(6,3),"2023":(3,-12),"1987":(-19,2)}[t.get_text()]
    elif n==6:
        a,b=axs
        fig.set_size_inches(W,3.20)
        a.set_position((.094,.225,.365,.58));b.set_position((.586,.225,.36,.58))
        heading(fig,.018,.923,"a","Fire emissions by ecosystem")
        heading(fig,.51,.923,"b","Fire emissions and drought")
        grid(a);grid(b)
        a.set_ylabel("Equatorial Asia fire emission (TgC yr$^{-1}$)")
        b.set_xlabel("July–September precipitation deficit (mm)\nNegative values indicate a surplus")
        legend(a,loc="upper center",bbox_to_anchor=(.50,-.237),ncol=3,fontsize=6.4,handlelength=1,columnspacing=.7)
        legend(b,loc="upper left",fontsize=6.2)
        for t in b.texts:
            if t.get_text().startswith("dashed:"):
                t.set_text("Dashed guides: TgC per mm of deficit")
                t.set_position((.01,.73))
                t.set_fontsize(6)
            if hasattr(t,"xyann") and "(" in t.get_text():
                yr=t.get_text()[:4]
                t.xyann={"2006":(-6,4),"2015":(-2,4),"2019":(-1,4),"2023":(3,3),"2026":(3,-10)}[yr]
                t.set_ha("right" if yr in {"2015","2006"} else "left")
        for t in a.texts:
            if "total only" in t.get_text():t.set_x(.12)
            elif "before" in t.get_text():t.set_x(1.15);t.set_y(507)
            elif "lower bound" in t.get_text(): t.set_x(4.8)
            elif t.get_text()=="after":t.set_y(507)
    elif n==7:
        a,b,c=axs
        fig.set_size_inches(W,3.35)
        a.set_position((.083,.34,.19,.48));b.set_position((.38,.34,.225,.48));c.set_position((.72,.34,.245,.48))
        heading(fig,.013,.935,"a","Loss per event")
        heading(fig,.297,.935,"b","Cumulative loss")
        heading(fig,.65,.935,"c","Exceedance probability")
        for ax in axs:grid(ax)
        a.set_ylabel("Loss (years of mean land sink)")
        b.set_ylabel("Share of 30-year sink (%)")
        c.set_ylabel("Probability that losses\nexceed the buffer (%)")
        b.set_xlabel("Strong events in 30 years")
        c.set_xlabel("Buffer share (%)")
        handles,labels=b.get_legend_handles_labels()
        b.legend(handles,["Three-event range","Mean gross loss","Observed event frequency","Net of 2–3 yr repayment"],loc="upper left",bbox_to_anchor=(-.25,-.29),fontsize=6.35)
        legend(c,loc="upper left",bbox_to_anchor=(-.23,-.29),ncol=1,fontsize=6.35,handlelength=2)
        for t in b.texts:
            if "REDD+" in t.get_text():
                t.set_text("Mean REDD+ buffer");t.set_fontsize(6);t.set_x(4.98)
        for t in c.texts:
            if "California" in t.get_text():
                t.set_text("California protocol");t.set_fontsize(6.2)
    write(fig,name)

old.save = finish

@lru_cache(maxsize=3)
def relief_image(extent):
    """Crop the bundled, georeferenced Natural Earth relief. Downsample for print."""
    raw=Image.open(old.ss.DATA/"ne_gray_50m_sr_w_75N_60S.png")
    lon0,lon1,lat0,lat1=extent
    nx,ny=raw.size
    c0,c1=round(nx*(lon0+180)/360), round(nx*(lon1+180)/360)
    r0,r1=round(ny*(75-lat1)/135), round(ny*(75-lat0)/135)
    sub=raw.crop((c0,r0,c1,r1))
    # Apply the ocean key before resampling to avoid dark outlines at coastlines.
    lut=[round(160+79*np.clip((i-119)/113,0,1)) if i!=106 else 255 for i in range(256)]
    sub=sub.point(lut)
    sub.thumbnail((2400,1200),Image.Resampling.LANCZOS)
    return np.asarray(sub)

PLATE=ccrs.PlateCarree()
def base_map(ax,extent):
    ax.set_extent(extent,crs=PLATE)
    ax.imshow(relief_image(extent),extent=extent,origin="upper",cmap="gray",vmin=0,vmax=255,transform=PLATE,interpolation="antialiased")
    ax.spines["geo"].set_edgecolor("#a8b6b8");ax.spines["geo"].set_linewidth(.5)

def regional():
    apply_style()
    original=old.save
    original_map=old.region_map
    old.save=lambda fig,name: capture.append(fig)
    # The submission's validated plotting functions supply the panel-a point series and heatmaps.
    # Its colourbar needs a ScalarMappable even while the map is being replaced.
    from matplotlib.cm import ScalarMappable
    old.region_map=lambda ax,ev,G,norm,cmap: ScalarMappable(norm, cmap)
    capture=[]
    try: old.f2_regional()
    finally: old.save=original;old.region_map=original_map
    fig,=capture
    a,m15,m23,bar,h15,h23=fig.axes
    for ax in (m15,m23):ax.remove()
    fig.set_size_inches(W,5.74)
    a.set_position((.087,.572,.278,.285));a.set_ylim(-.32,3.32);a.set_ylabel("Tropical land anomaly (PgC)")
    grid(a);a.set_yticks([0,1,2,3]);format_text(a)
    l=a.get_legend()
    a.legend(l.legend_handles,[t.get_text().replace("OCO-2 MIP members (bar: median)","MIP members (bar: median)").replace("This study","This study (annual)") for t in l.texts],loc="upper left",bbox_to_anchor=(-.14,-.11),ncol=2,columnspacing=.5,fontsize=6.1,handlelength=1)
    heading(fig,.013,.95,"a","Tropical land anomaly")
    heading(fig,.398,.95,"b","Regional median anomalies")
    G=old.geo()
    reg,late,lone,lf,mlat,mlon=G
    # Use native 4° × 5° TransCom assignment; 0.5° land fraction controls display opacity only.
    ri=np.clip(np.searchsorted(late,mlat,side="right")-1,0,reg.shape[0]-1)
    ci=(np.searchsorted(lone,mlon,side="right")-1)%reg.shape[1]
    idx=reg[ri[:,None],ci[None,:]]
    norm=TwoSlopeNorm(vmin=-1.4,vcenter=0,vmax=1.4)
    extent=(-100,158,-39,39)
    for ev,y,ma in [("2015",.752,0),("2023",.535,1)]:
        ax=fig.add_axes((.432,y,.506,.19),projection=PLATE)
        base_map(ax,extent)
        ps=[k for k,_ in old.PROD_EN if k!="this_project_2015_2020" and old.regions(k,ev) is not None]
        med={r:np.median([old.regions(k,ev)[r] for k in ps]) for r in old.TROP}
        values=np.full(idx.shape,np.nan)
        for k,v in med.items():values[idx==old.REGKEYS.index(k)]=v
        colors=DIVERGE(norm(np.ma.masked_invalid(values)));colors[...,3]=np.isfinite(values)*np.clip(lf,0,1)
        ax.imshow(colors,extent=(-180,180,-90,90),origin="lower",transform=PLATE,interpolation="nearest",zorder=2)
        for k,(x,lat) in zip(old.TROP,[(-60,-5),(18,12),(23,-16),(105,10)]):
            ax.text(x,lat,old.n2(med[k]),ha="center",va="center",size=6.9,color=INK,weight="bold",path_effects=old.ss.halo("white",1.6))
        ax.text(.014,.065,f"{old.EVLAB[ev]}  ·  {len(ps)} products",transform=ax.transAxes,size=6.5,weight="bold",bbox=dict(fc="white",ec="none",pad=1,alpha=.92))
        old.ss.lon_lat_ticks(ax,[-90,-30,30,90,150],[-30,0,30],fs=6)
        ax.tick_params(length=1.8)
        if ev=="2015":ax.set_xticklabels([])
    bar.set_position((.95,.581,.011,.28))
    bar.set_ylabel("");bar.set_title("PgC",fontsize=6.4,pad=3)
    cb=bar._colorbar
    cb.update_normal(ScalarMappable(norm,DIVERGE));cb.set_ticks([-1.4,-.7,0,.7,1.4]);bar.tick_params(labelsize=5.7,length=1.5)
    for ax,x,ev,ltr in [(h15,.14,"2015","c"),(h23,.622,"2023","d")]:
        ax.set_position((x,.095,.338,.265));ax.images[0].set_cmap(DIVERGE)
        heading(fig,x-.119,.396,ltr,old.EVLAB[ev]+" by product")
        for t in list(ax.texts):
            if "by product" in t.get_text(): t.set_fontsize(6.5);t.set_color(INK)   # event label of the panel (no title)
            else:
                t.set_fontsize(6.55)
                v=float(t.get_text().replace("−","-"));t.set_color("white" if abs(v)>1.02 else INK)
        ax.tick_params(labelsize=6.65)
    write(fig,"fig2_regional.png")

def evidence():
    apply_style()
    fig=plt.figure(figsize=(W,3.52))
    ax=fig.add_axes((.015,.07,.97,.88))
    ax.axis("off")
    ax.set(xlim=(0,100),ylim=(-.8,7.60))
    data=old.evidence_counts()
    rows=[
        ("land","Excess CO$_2$ came from land","Ocean sources: ocean anomaly smaller than land"),
        ("source","Tropical land was a net source","Inversion products, hypothesis H1"),
        ("sync","All four tropical regions released carbon","Inversion products"),
        ("fire","Fire was less than half of the loss","Inversion products, GFED5.1"),
        ("heat","Tropical land was warmer than normal","Five regions, ERA5"),
        ("lead","Products agree on the largest-loss region","Largest group of inversion products"),
        ("driver","Temperature dominates the non-fire flux","Product–region regressions")]
    columns=[("1997","1997–98"),("2009","2009–10"),("2015","2015–16"),("2023","2023–24"),("all","Pooled")]
    xpos=[42,52.4,62.8,73.2,84.2]
    ax.add_patch(Rectangle((80.7,-.42),19.3,7.63,fc="#eef3f4",ec="none",zorder=-2))
    ax.text(.7,7.01,"Response feature and evidence base",weight="bold",size=7.7)
    for j,(_,lab) in enumerate(columns):
        ax.text(xpos[j]+1.1,7.01,lab,ha="center",weight="bold",size=7)
    for i,(key,title,base) in enumerate(rows):
        y=6.41-i
        ax.hlines(y+.43,.6,99.5,lw=.5,color="#cad3d5")
        ax.text(.7,y+.075,title,size=7.2,weight="bold",va="center")
        ax.text(.7,y-.255,base,size=6.2,color=MUTED,va="center")
        for j,(ev,_) in enumerate(columns):
            x=xpos[j]
            if ev not in data[key]:
                ax.text(x+.7,y-.04,"–",va="center",ha="center",color=MUTED)
                continue
            n,den=data[key][ev]
            frac=n/den
            color,label=(BLUE,"Robust") if frac>=.8 else ((AMBER,"Mixed") if frac>=.5 else ("#819094","Not robust"))
            if frac:
                ax.scatter(x,y,s=112*frac,c=color,edgecolors=INK if ev=="all" else "none",linewidths=.42,zorder=3)
            ax.text(x+1.72,y,f"{n}/{den}",va="center",size=6.4)
            if ev=="all":ax.text(91.1,y,label,va="center",weight="bold",color="#955511" if label=="Mixed" else (BLUE if label=="Robust" else MUTED),size=6.55)
    ax.text(.7,-.39,"Circle area = share of supporting cases     Robust ≥80%     Mixed 50–<80%     Not robust <50%     –  No event-specific estimate",size=6.35,color=MUTED)
    write(fig,"fig8_evidence.png")

def mechanism():
    apply_style()
    fig=plt.figure(figsize=(W,5.04))
    heading(fig,.015,.956,"a","Tropical carbon release and regional climate")
    ax=fig.add_axes((.026,.58,.515,.35),projection=PLATE)
    base_map(ax,(-98,150,-40,39))
    med15,count15=schematic.med_net("2015")
    med23,count23=schematic.med_net("2023")
    reg_names=["Trop. S. America","N. Africa","S. Africa","Tropical Asia"]
    positions=[(-60,-5),(14,12),(25,-15),(103,12)]
    colors=(RED,DARKRED)
    # Areas in square points per PgC, identical for net and fire in both events.
    area=66
    for i,r in enumerate(old.TROP):
        x,y=positions[i]
        for dx,yr,nets,color in [(-4.5,"2015",med15,RED),(4.5,"2023",med23,DARKRED)]:
            xx=x+dx
            ax.scatter(xx,y,s=area*nets[r],color=color,edgecolors=INK,linewidths=.45,zorder=4)
            fire=schematic.med_fire(yr,r)
            if fire>0:ax.scatter(xx,y,s=area*fire,color=old.ss.GOLD,edgecolors=INK,linewidths=.35,zorder=5)
        ax.text(x,y+(8.3 if i in (1,3) else -10),reg_names[i],ha="center",size=6.55,weight="bold",path_effects=old.ss.halo("white",1.8))
    ax.scatter(*schematic.EQAS,marker="*",s=69,c=old.ss.GOLD,edgecolors=INK,linewidth=.52,zorder=4)
    ax.set_xticks([]);ax.set_yticks([])
    for i,(c,t) in enumerate([(RED,"2015–16 net"),(DARKRED,"2023–24 net"),(old.ss.GOLD,"GFED5.1 fire")]):
        fig.add_artist(Line2D([.046+i*.163],[.583],marker="o",ms=5,markerfacecolor=c,markeredgecolor=INK,markeredgewidth=.4,ls="none",transform=fig.transFigure))
        fig.text(.058+i*.163,.583,t,size=6.8,va="center")
    fig.text(.035,.542,"Circle area",size=6.3,color=MUTED,va="center")
    for x,v in [(.14,.25),(.239,.5),(.337,1)]:
        fig.add_artist(Line2D([x],[.542],marker="o",ms=np.sqrt(area*v),mfc="white",mec=INK,mew=.45,ls="none",transform=fig.transFigure))
        fig.text(x+.013,.542,f"{v:g} PgC",size=6.3,color=MUTED,va="center")
    tb=fig.add_axes((.571,.544,.405,.347))
    tb.axis("off");tb.set(xlim=(0,1),ylim=(-.4,5))
    cols=[0,.391,.532,.684,.807,.95]
    tb.text(.46,4.24,"Net (PgC)",size=6.6,ha="center",weight="bold")
    tb.text(.817,4.24,"2015–16 climate (σ)",size=6.6,ha="center",color="#765126",weight="bold")
    for x,lab in zip(cols,["Region","15–16","23–24","T","VPD","Soil"]):
        tb.text(x,3.77,lab,size=6.35,ha="left" if x==0 else "center",color=MUTED)
    sd=old.J["r1_drivers"]["event_window_anomaly_in_sd"]
    for i,(r,label) in enumerate(zip(old.TROP,reg_names)):
        y=3.20-i*.64
        tb.axhline(y+.37,color=GRID,lw=.65)
        for j,(x,lab) in enumerate(zip(cols,[label,schematic.num(med15[r],2,True),schematic.num(med23[r],2,True)]+[schematic.num(sd[k][r]["2015"],1,True) for k in ("t2m_K","vpd_kPa","soilwater_root_m3m3")])):
            tb.text(x,y,lab,ha="left" if j==0 else "center",size=6.55,color=INK if not j else ([RED,DARKRED][j-1] if j<3 else "#765126"))
    tb.text(0,.63,f"Net medians from {count15} and {count23} inversions, respectively.",color=MUTED,size=6.3)
    tb.text(0,.11,"T, temperature  ·  Soil, root-zone soil water",color=MUTED,size=6.3)
    ps=old.J["r1_process_split"]["products"]
    eqnet=np.median([ps[p]["net"]["2015"]["regions"]["TA_EQAS_part"] for p in schematic.FIRE_PRODS])
    eqfire=schematic.med_fire("2015","TA_EQAS_part")
    peat=old.J["r3_fire_peat"]["years"]["2015"]["peat"]/1000
    fig.add_artist(Line2D([.041],[.484],marker="*",ms=8,mfc=old.ss.GOLD,mec=INK,mew=.5,ls="none",transform=fig.transFigure))
    fig.text(.054,.477,f"Equatorial Asia, 2015–16    Net {eqnet:+.2f} PgC   ·   GFED5.1 fire {eqfire:.2f} PgC   ·   Peat fires {peat:.2f} PgC",size=6.9)
    heading(fig,.015,.408,"b","Global budget contributions")
    b=fig.add_axes((.098,.146,.397,.210))
    schematic.panel_budget(b)
    b.set_ylabel("Added to atmosphere\n(PgC over two years)",size=7)
    grid(b)
    b.get_legend().remove()
    labels=["Fossil emissions","Land-use change","Ocean sink","Residual land sink"]
    handles=[Rectangle((0,0),1,1,fc=c,ec=INK,lw=.35) for c in (old.ss.GREY,"#9C6B3C",old.ss.BLUE,old.ss.RED)]
    b.legend(handles,labels,loc="upper center",bbox_to_anchor=(.45,-.22),ncol=2,columnspacing=.85,handlelength=1.2,fontsize=6.3)
    heading(fig,.54,.408,"c","Thirty-year sink and buffer")
    C=old.J["r3_buffer"]["C"]
    gross=C["loss_fraction_of_30yr_sink"]["k_emp"]
    net=schematic.net_buffer()["share_k_emp_mean_net"]
    buf=C["buffer_reference"]
    c=fig.add_axes((.56,.22,.409,.136))
    c.set(xlim=(-.1,10.1),ylim=(-.1,3.1),aspect="equal");c.axis("off")
    for i in range(30):
        x=i%10;y=2-i//10
        c.add_patch(Rectangle((x,y),.88,.88,fc="#dae6df",ec="none"))
        for f,color in ((gross,PALE),(net,RED)):
            frac=np.clip(30*f-i,0,1)
            if frac>0:c.add_patch(Rectangle((x,y),frac*.88,.88,fc=color,ec="none"))
        frac=np.clip(30*buf-(29-i),0,1)
        if frac>0:c.add_patch(Rectangle((x+.88*(1-frac),y),frac*.88,.88,fc=old.ss.GREY,ec="none"))
    for i,(col,s) in enumerate([("#dae6df","One square = one year of mean sink"),(PALE,f"Gross event loss: {100*gross:.0f}% ({C['k_per_30yr_empirical']:.1f} events per 30 yr)"),(RED,f"Loss remaining after 2–3 years: {100*net:.0f}%"),(old.ss.GREY,f"Average REDD+ natural-risk buffer: {100*buf:.0f}%")]):
        y=.19-i*.040
        fig.add_artist(Rectangle((.575,y-.004),.011,.015,fc=col,ec="none",transform=fig.transFigure))
        fig.text(.595,y,s,size=6.65,va="baseline")
    sink=[v["sink_years"] for v in old.J["r3_buffer"]["B"]["events"].values()]
    fig.text(.575,.022,f"One strong event: {min(sink):.2f}–{max(sink):.2f} years of mean sink.",size=6.3,color=MUTED)
    write(fig,"fig9_mechanism.png")

functions=[old.f1_global,regional,old.f3_fire,old.f4_drivers,old.f5_forecast,old.f6_fire_drought,old.f7_buffer,evidence,mechanism]
for number in args.figures:
    functions[number-1]()
