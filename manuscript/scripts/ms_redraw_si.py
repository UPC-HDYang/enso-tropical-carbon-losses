"""CEE Supplementary Figs. S1–S6 as redrawn by the author on 2026-11-26 (redraw_supplement.py, SHA-256 fc087e76ef3ccc5a), run on the
project: the stored results (report_20261106/source_data, the same numbers as the package's 04_source_data/results), the country
mask of the credit analysis (manuscript/external/credits) and the Natural Earth 1:50m grey shaded relief (figstyle/data).
Figure specifications (26 November 2026): bold panel letters only, no titles inside the figures (event, region
and observing-mode labels inside the panels instead), 180 mm wide; PNG at 600 dpi (documents) and 1,200 dpi (hires/, submission)
plus vector PDF.

Usage (from manuscript/scripts): python -B ms_redraw_si.py [--figures 1 2 ...]
Requires Python 3.12, NumPy, Matplotlib 3.11, Pillow and Cartopy 0.26 (the nature-figures environment). No network access is used.
"""
import argparse
import json
import sys
from datetime import date, timedelta
from pathlib import Path

import cartopy.crs as ccrs
import matplotlib
matplotlib.use("Agg")
import matplotlib.dates as mdates
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm
from matplotlib.lines import Line2D
from matplotlib.ticker import MaxNLocator
import numpy as np
from PIL import Image

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import ms_common as mc  # noqa: E402  (stored results J, manuscript folder)

INK, MUTE, GRID = "#253442", "#546371", "#dde3e6"
BLUE, RED, TEAL = "#206391", "#b34834", "#14806c"
TROPICAL_LAND = [
    ("SA_tropical", "Tropical S. America"), ("N_Africa", "Northern Africa"),
    ("S_Africa", "Southern Africa"), ("Trop_Asia", "Tropical Asia"),
]
TROPICAL_OCEANS = [
    ("trop_Atlantic", "Tropical Atlantic"), ("trop_Pacific", "Tropical Pacific"),
    ("trop_Indian", "Tropical Indian"),
]
EVENTS = [(date(2015,7,1), date(2016,7,1)), (date(2023,7,1), date(2024,7,1)),
          (date(2026,7,1), date(2026,10,1))]
REGION_COLORS = ["#087e69", "#ae6e08", "#bd493a", "#286da3"]
plt.rcParams.update({
    "font.family": "sans-serif", "font.sans-serif": ["DejaVu Sans", "Arial"],
    "font.size": 8, "axes.labelsize": 8, "xtick.labelsize": 7, "ytick.labelsize": 7,
    "legend.fontsize": 7, "legend.frameon": False, "legend.handlelength": 2.1,
    "legend.handletextpad": .5, "legend.columnspacing": 1.25,
    "axes.spines.right": False, "axes.spines.top": False,
    "axes.edgecolor": MUTE, "axes.linewidth": .65, "axes.labelcolor": INK,
    "text.color": INK, "xtick.color": INK, "ytick.color": INK,
    "xtick.major.width": .65, "ytick.major.width": .65,
    "xtick.major.size": 3, "ytick.major.size": 3,
    "pdf.fonttype": 42, "ps.fonttype": 42, "axes.axisbelow": True,
    "savefig.facecolor": "white", "figure.facecolor": "white",
    "mathtext.fontset": "dejavusans", "mathtext.default": "regular",
})


def load(name):
    return mc.J[name]


LETTERS = []                                   # (axes, letter, x shift) of the figure being drawn


def place_letters(fig):
    """bold 8 pt panel letters just above the top left of each panel (its tight box: axis labels, legends and labels above the
    axes), so that they cover nothing; letters of one row at one height; a negative shift moves a letter left of a panel
    without a y-axis label"""
    fig.canvas.draw()
    r = fig.canvas.get_renderer()
    W, H = fig.bbox.width, fig.bbox.height
    spots = [(ax.get_tightbbox(r), letter, dx) for ax, letter, dx in LETTERS]
    spots.sort(key=lambda t: -t[0].y1)
    rows = []
    for b, letter, dx in spots:
        if rows and abs(rows[-1][0][0].y1-b.y1)/H < .04:
            rows[-1].append((b, letter, dx))
        else:
            rows.append([(b, letter, dx)])
    for row in rows:
        y = max(b.y1 for b, _, _ in row)/H+.6/25.4/fig.get_size_inches()[1]
        for b, letter, dx in row:
            fig.text(max(.004, b.x0/W+dx), y, letter, fontsize=8, fontweight="bold", va="bottom", ha="left", color=INK)
    LETTERS.clear()


def crop_box(fig, pad_mm=1.5):
    """the full figure width; white space above and below the drawn content cropped (inches, for savefig)"""
    from matplotlib.transforms import Bbox
    fig.canvas.draw()
    r = fig.canvas.get_renderer()
    ext = [ax.get_tightbbox(r) for ax in fig.axes if ax.get_visible()]
    ext += [t.get_window_extent(r) for t in fig.texts if t.get_visible() and t.get_text().strip()]
    ext += [a.get_window_extent(r) for a in list(fig.legends)+list(fig.artists) if a.get_visible()]
    ext = [b for b in ext if b is not None and b.height > 0]
    dpi, (w, h) = fig.dpi, fig.get_size_inches()
    return Bbox([[0, max(0, min(b.y0 for b in ext)/dpi-pad_mm/25.4)], [w, min(h, max(b.y1 for b in ext)/dpi+pad_mm/25.4)]])


def save(fig, stem):
    place_letters(fig)
    assert fig.get_size_inches()[0]*25.4 <= 180.05, stem                          # Nature width
    box = crop_box(fig)
    fig.savefig(OUTPUT / (stem + ".pdf"), dpi=400,
                metadata={"CreationDate": None, "Creator": "Matplotlib"}, bbox_inches=box)
    fig.savefig(OUTPUT / (stem + ".png"), dpi=DPI, bbox_inches=box)
    fig.savefig(OUTPUT / "hires" / (stem + ".png"), dpi=DPI_HIRES, bbox_inches=box)
    plt.close(fig)


def grid(ax):
    ax.grid(axis="y", color=GRID, linewidth=.52)


def panel(ax, letter, corner=None, bold=False, dx=0.0, where="top"):
    """panel letter (placed by save(); no titles inside the figures) and, where the panel needs it, a label inside the axes
    (top or bottom left, where it covers no data)"""
    LETTERS.append((ax, letter, dx))
    if corner:
        y, va = (.975, "top") if where == "top" else (.03, "bottom")
        ax.text(.012, y, corner, transform=ax.transAxes, va=va, ha="left", fontsize=7, zorder=8,
                fontweight="bold" if bold else "normal")


def lag():
    d = load("r1r2_global")["lag"]
    fig, ax = plt.subplots(figsize=(4.8,3.32))
    fig.subplots_adjust(left=.14, right=.965, top=.77, bottom=.17)
    x = np.arange(13)
    for key, c, m, ls, label in [
        ("corr_by_lag", BLUE, "o", "-", "All months, 1980–2025"),
        ("corr_by_lag_without_volcanic_descriptive", TEAL, "s", "--",
         "Excluding 1982–1984 and 1991–1993"),
    ]:
        ax.plot(x, [d[key][str(i)] for i in x], color=c, marker=m, linestyle=ls, ms=4.0,
                markerfacecolor="white" if ls == "--" else c, lw=1.45, label=label)
    chosen = d["lag_months"]
    ax.axvline(chosen, color=RED, linestyle=":", lw=1.2, zorder=1)
    ax.text(chosen+.22,.70,f"Selected lag · {chosen} months",fontsize=7.4,
            color=RED, va="center")
    ax.set(xlim=(-.3,12.3), ylim=(.17,.735), xticks=x,
           xlabel="Lag of CO₂ growth rate behind Niño-3.4 (months)",
           ylabel="Correlation coefficient")
    grid(ax)
    ax.legend(loc="lower left", bbox_to_anchor=(-.01,1.055), borderaxespad=0, fontsize=7.4)
    save(fig,"figS1_lag")


def oco2():
    series = load("oco2_anomaly")["series"]
    fig, axes = plt.subplots(3,1,figsize=(180/25.4,6.56), sharex=True)
    fig.subplots_adjust(left=.102,right=.98,top=.90,bottom=.083,hspace=.57)
    for ax,(letter,mode,title,regions) in zip(axes, [
        ("a","LN","Land nadir",TROPICAL_LAND),("b","LG","Land glint",TROPICAL_LAND),
        ("c","OG","Ocean glint",TROPICAL_OCEANS),
    ]):
        for start,stop in EVENTS:
            ax.axvspan(start,stop,color="#e4e7e9",lw=0,zorder=0)
        ax.axhline(0,color=MUTE,lw=.6)
        for (k,name),color in zip(regions,REGION_COLORS):
            d = series[f"{k}|{mode}"]
            keys=sorted(d)
            ax.plot([date.fromisoformat(s+"-15") for s in keys],
                    [np.nan if d[s] is None else d[s] for s in keys],
                    color=color, lw=1.0, label=name)
        ax.set_ylabel(title+"\nXCO₂ anomaly (ppm)")              # the observing mode (no title, no label over the data)
        ax.yaxis.set_major_locator(MaxNLocator(nbins=4, steps=[1,2,2.5,5,10]))
        panel(ax,letter)
        ax.legend(loc="lower left", bbox_to_anchor=(0,1.18), ncols=len(regions),
                  borderaxespad=0, fontsize=7.0)
    from matplotlib.patches import Patch
    fig.legend(handles=[Patch(facecolor="#e4e7e9",label="Event window")],
               loc="upper right", bbox_to_anchor=(.983,.970),borderaxespad=0,fontsize=6.7)
    axes[-1].set_xlim(date(2014,8,1),date(2026,10,10))
    axes[-1].xaxis.set_major_locator(mdates.YearLocator(2))
    axes[-1].xaxis.set_major_formatter(mdates.DateFormatter("%Y"))
    axes[-1].set_xlabel("Year")
    save(fig,"figS2_oco2")


def asian_flux():
    base = load("h2_trop_asia")["trop_asia_B0_PgC_yr"]
    ext = load("planb_h2b_2023_2024_add1")["annual_trop_asia_PgC_yr"]
    years = sorted(set(base["all"]) | set(ext["all"]))
    flux = {}
    for case in ("all","noOGind"):
        assert all(base[case][y] == ext[case][y] for y in base[case].keys() & ext[case].keys())
        flux[case] = [{**ext[case],**base[case]}[y] for y in years]
    x=np.array(years,dtype=int)
    fig,ax=plt.subplots(figsize=(6,3.04))
    fig.subplots_adjust(left=.12,right=.97,top=.82,bottom=.21)
    grid(ax)
    ax.axhline(0,color=MUTE,lw=.65)
    ax.vlines(x,flux["all"],flux["noOGind"],color="#96a7b0",lw=1.35,zorder=2)
    ax.scatter(x,flux["all"],s=26,facecolor=BLUE,edgecolor="white",linewidth=.5,
               zorder=3,label="All OCO-2 data")
    ax.scatter(x,flux["noOGind"],s=24,marker="D",facecolor="white",edgecolor=TEAL,
               linewidth=1.2,zorder=3,label="Without tropical Indian Ocean glint")
    ax.set(xticks=x,xticklabels=[str(y)+("*" if y==2023 else "") for y in x],
           ylim=(-1.92,.12),xlim=(2014.6,2024.4),
           ylabel="Tropical Asia B0 flux (Pg C yr⁻¹)")
    ax.text(.00,-.24,"* 2023 was not pre-specified (Supplementary Note 7).",
            transform=ax.transAxes,fontsize=7,color=MUTE)
    ax.text(1,-.24,"Negative values indicate uptake.",transform=ax.transAxes,fontsize=7,color=MUTE,ha="right")
    ax.legend(loc="lower left",bbox_to_anchor=(0,1.04),borderaxespad=0,ncol=2)
    save(fig,"figS3_trop_asia")


def fire():
    d = load("r3_fire_timing")
    fig,(a,b) = plt.subplots(1,2,figsize=(180/25.4,3.21),gridspec_kw={"width_ratios":[1.33,1]})
    fig.subplots_adjust(left=.083,right=.978,top=.73,bottom=.19,wspace=.30)
    for ax in (a,b):
        grid(ax)
    panel(a,"a",corner="Equatorial Asia")
    panel(b,"b")
    colors=["#59646b","#719bbb",BLUE,TEAL,"#b78423",RED]
    markers=["s","v","o","^","D","o"]
    daily=d["daily_2026_TgC"]
    last=date.fromisoformat(max(daily))
    for year,color,marker in zip(["1997","2006","2015","2019","2023","2026"],colors,markers):
        monthly=d["monthly_TgC"][year]
        # The source accumulator has 12 elements, although coverage ends on 3 November.
        if int(year)==last.year:
            monthly=monthly[:last.month]
        a.plot(np.arange(1,len(monthly)+1),monthly,color=color,marker=marker,ms=2.7,
               lw=1.4 if year=="2026" else 1.0,label=year,zorder=4 if year=="2026" else 2)
    a.plot(last.month,monthly[-1],marker="o",ms=4,mfc="white",mec=RED,zorder=6)
    peak=max(d["monthly_TgC"]["2015"])
    a.axhline(peak,color=BLUE,ls="--",lw=.8,zorder=1)
    a.text(1.0,peak+7,"2015 peak",color=BLUE,fontsize=6.8)
    a.set(xlim=(.7,12.3),xticks=range(1,13),xticklabels=list("JFMAMJJASOND"),
          ylabel="Fire carbon (Tg C per month)",ylim=(-7,292),xlabel="Month")
    a.legend(loc="lower left",bbox_to_anchor=(-.01,1.2),borderaxespad=0,ncols=3,
             labelspacing=.25,handlelength=1.65)
    # Use calendar coordinates so that the unobserved 12 October is an actual gap.
    first=date.fromisoformat(min(daily))
    dates=[first+timedelta(days=i) for i in range((last-first).days+1)]
    missing=[t.isoformat() for t in dates if t.isoformat() not in daily]
    assert missing == [d for d in d["missing_days_2026"] if first.isoformat()<=d<=last.isoformat()]
    b.plot(dates,[daily.get(t.isoformat(),np.nan) for t in dates],color=RED,lw=1.15)
    b.xaxis.set_major_locator(mdates.MonthLocator())
    b.xaxis.set_major_formatter(mdates.DateFormatter("%b"))
    b.set(xlim=(first-timedelta(days=2),last+timedelta(days=2)),ylabel="Fire carbon (Tg C per day)",
          xlabel="Month (2026)",ylim=(0,None))
    fig.text(.083,.026,"2026 coverage ends on 3 November. The open point shows 1–3 November. Data for 12 October are missing.",
             fontsize=6.8,color=MUTE)
    save(fig,"figS4_fire_timing")


def credit_maps():
    x=load("r3_credit_exposure")
    geo=mc.MS/"external"/"credits"
    ids=np.load(geo/"country_grid_0p25.npy")
    names=json.loads((geo/"country_names.json").read_text())
    credits=x["credits"]["weights"]["W0_issued_snapshot"]
    relief_path=mc.MS.parent/"figstyle/data/ne_gray_50m_sr_w_75N_60S.png"
    # Pixel-edge registration follows the bundled Natural Earth georeferencing.
    bounds=(-112,161,-58,23)
    with Image.open(relief_path) as terrain:
        width,height=terrain.size
        west,east,south,north=bounds
        c0=int((west+180)*width/360); c1=int((east+180)*width/360)
        r0=int((75-north)*height/135); r1=int((75-south)*height/135)
        raw=np.asarray(terrain.crop((c0,r0,c1,r1)).resize(((c1-c0)//3,(r1-r0)//3),
                                                            Image.Resampling.NEAREST))
    land=raw[raw!=106]
    lo,hi=np.percentile(land,[1,99.5])
    grey=.71+.22*np.clip((raw.astype(float)-lo)/(hi-lo),0,1)
    grey[raw==106]=1.
    extent=(-180+360*c0/width,-180+360*c1/width,75-135*r1/height,75-135*r0/height)
    lat=-90+.125+np.arange(720)*.25; lon=-180+.125+np.arange(1440)*.25
    pos={}
    for name in credits:
        mask=ids==names.index(name)
        assert mask.any()
        rows,cols=np.nonzero(mask)
        w=np.cos(np.radians(lat[rows]))
        pos[name]=(np.average(lon[cols],weights=w), np.average(lat[rows],weights=w))
    fig=plt.figure(figsize=(180/25.4,4.85))
    crs=ccrs.PlateCarree()
    cmap=plt.get_cmap("RdBu_r")
    norm=TwoSlopeNorm(vmin=-180,vcenter=0,vmax=180)
    for ev,letter,yr,bottom in [("2015","a","2015–16",.568),("2023","b","2023–24",.145)]:
        ax=fig.add_axes([.068,bottom,.905,.369],projection=crs)
        ax.set_extent(bounds,crs=crs)
        ax.imshow(grey,cmap="gray",vmin=0,vmax=1,extent=extent,origin="upper",transform=crs,
                  interpolation="antialiased",zorder=0)
        e=x["exposure"][ev]
        field=np.full(ids.shape,np.nan)
        for name in credits:
            val=e["countries"][name]["net_median_gC_m2"]
            assert -180 < val < 180
            field[ids==names.index(name)]=val
        # Exact 0.25 degree cells; geographic coordinates refer to cell edges.
        ax.imshow(np.ma.masked_invalid(field),extent=(-180,180,-90,90),origin="lower",
                  transform=crs,cmap=cmap,norm=norm,interpolation="nearest",zorder=2)
        for name,value in sorted(credits.items(),key=lambda item:-item[1]):
            solid=e["countries"][name]["net_all_source"]
            ax.scatter(*pos[name],s=4+1.2*value/1e6,facecolors="none",edgecolors=INK,
                       linewidth=.9 if solid else .72,linestyle="-" if solid else (0,(1.5,1)),
                       zorder=3,transform=crs)
        ax.set_xticks([-90,-60,-30,0,30,60,90,120,150],crs=crs)
        ax.set_xticklabels(["90°W","60°W","30°W","0°","30°E","60°E","90°E","120°E","150°E"])
        if ev == "2015":
            ax.tick_params(axis="x", labelbottom=False, bottom=False)
        ax.set_yticks([-45,-30,-15,0,15],crs=crs)
        ax.set_yticklabels(["45°S","30°S","15°S","0°","15°N"])
        ax.tick_params(labelsize=6.6,pad=2)
        for s in ax.spines.values(): s.set_linewidth(.6)
        panel(ax,letter,corner=yr,bold=True,where="bottom")      # over the open Pacific
        share=e["credit_shares"]["W0_issued_snapshot"]["net_all_source"]
        ax.text(1,1.05,f"{share:.0%} of issued credits in countries with a net source in every product",
                fontsize=7,ha="right",va="bottom",transform=ax.transAxes)
        if ev=="2015":
            x0,y0=-105,0
            dx=1000/111.32
            ax.plot([x0,x0+dx],[y0,y0],lw=1.65,color=INK,solid_capstyle="butt",transform=crs)
            ax.text(x0,y0+3,"1,000 km",fontsize=6.5,transform=crs)
        else:
            handles=[Line2D([],[],ls="none",marker="o",mfc="none",mec=INK,mew=.8,
                            ms=np.sqrt(4+1.2*v),label=str(v)) for v in (10,50,100)]
            ax.legend(handles=handles,title="Credits issued (Mt CO₂e)",ncols=3,
                      loc="lower right",borderpad=.5,labelspacing=.6,fontsize=6.8,
                      title_fontsize=6.8,handlelength=1.2,columnspacing=1.1,frameon=True,
                      facecolor="white",edgecolor="#c0c9ce",fancybox=False,framealpha=.97)
    bar=fig.colorbar(plt.cm.ScalarMappable(norm=norm,cmap=cmap),
                     cax=fig.add_axes([.224,.070,.595,.016]),orientation="horizontal",
                     ticks=[-180,-120,-60,0,60,120,180])
    bar.set_label("Median net land flux anomaly, July–June (g C m⁻²)",fontsize=7.4,labelpad=2)
    bar.ax.tick_params(labelsize=6.8,pad=1)
    bar.outline.set_linewidth(.45)
    save(fig,"figS5_credit_exposure")


CONTINENTS={
    "Americas": ("Argentina","Belize","Bolivia","Brazil","Chile","Colombia","Costa Rica",
                 "Guatemala","Guyana","Paraguay","Peru"),
    "Africa": ("Benin","Central African Rep.","Congo","Côte d'Ivoire","Dem. Rep. Congo",
               "Ethiopia","Guinea-Bissau","Kenya","Madagascar","Malawi","Sierra Leone",
               "Tanzania","Zambia","Zimbabwe"),
    "Asia and Oceania": ("Cambodia","Indonesia","Papua New Guinea"),
}
ISO={"Brazil":"BRA","Peru":"PER","Colombia":"COL","Indonesia":"IDN","Guyana":"GUY",
     "Cambodia":"KHM","Dem. Rep. Congo":"COD","Zimbabwe":"ZWE"}


def credit_scatter():
    x=load("r3_credit_exposure"); credits=x["credits"]["weights"]["W0_issued_snapshot"]
    areas=x["country_land_area_m2"]
    assert set(sum(CONTINENTS.values(),())) == set(x["countries"]) == set(credits)
    assert set(sorted(credits,key=credits.get,reverse=True)[:8]) == set(ISO)
    colors=dict(zip(CONTINENTS,[TEAL,"#c7832f","#7966a1"]))
    continent={c:name for name,group in CONTINENTS.items() for c in group}
    fig,axes=plt.subplots(1,2,figsize=(180/25.4,3.46),sharey=True)
    fig.subplots_adjust(left=.102,right=.976,bottom=.30,top=.86,wspace=.13)
    offsets={
        "2015":{"ZWE":(-13,10),"GUY":(-4,18),"IDN":(16,-11),"BRA":(11,12),
                "COD":(-12,-10),"KHM":(7,-9),"COL":(-12,-9),"PER":(12,8)},
        "2023":{"ZWE":(-17,8),"GUY":(-7,13),"IDN":(-11,-12),"BRA":(10,12),
                "COD":(-8,-12),"KHM":(3,15),"COL":(11,-9),"PER":(10,8)},
    }
    for ax,(ev,letter,yr) in zip(axes,[("2015","a","2015–16"),("2023","b","2023–24")]):
        e=x["exposure"][ev]
        ax.set_xscale("log"); ax.set_xlim(.040,330); ax.set_ylim(-.02,1.21)
        ax.set_xticks([.1,1,10,100],["0.1","1","10","100"])
        ax.set_yticks([0,.25,.5,.75,1.],["0","0.25","0.5","0.75","1"])
        ax.tick_params(which="minor",width=.35,length=1.8)
        for s in (.5,1):
            ax.axhline(s,color="#97a4a9",ls="--",lw=.65)
        points={}
        for c in sorted(credits,key=areas.get,reverse=True):
            v=np.array(list(e["countries"][c]["net_PgC"].values()))
            share=np.mean(v>0)
            xv=credits[c]/1e6
            assert ax.get_xlim()[0] < xv < ax.get_xlim()[1]
            points[c]=(xv,share)
            ax.scatter(xv,share,s=8+2.2*np.sqrt(areas[c]/1e9),color=colors[continent[c]],
                       alpha=.78,edgecolor=INK,lw=.45,zorder=3)
        for c,code in ISO.items():
            ax.annotate(code,points[c],xytext=offsets[ev][code],textcoords="offset points",
                        ha="center",va="center",fontsize=6.5,zorder=4,
                        bbox=dict(facecolor="white",edgecolor="none",alpha=.84,pad=.15),
                        arrowprops=dict(arrowstyle="-",color=MUTE,lw=.48,shrinkB=2.8,shrinkA=.7))
        panel(ax,letter,corner=yr,bold=True,dx=-.028 if letter=="b" else 0)
        sh=e["credit_shares"]["W0_issued_snapshot"]
        ax.text(.02,.036,f'Credits, source in every product   {sh["net_all_source"]:.1%}\n'
                f'Credits, source in at least half      {sh["net_majority_source"]:.1%}',fontsize=6.7,
                linespacing=1.4,transform=ax.transAxes,color=INK)
        ax.set_xlabel("Credits issued (Mt CO₂e)")
    axes[0].set_ylabel("Share of products with a net source")
    handles=[Line2D([],[],marker="o",ls="none",ms=5,mfc=c,mec=INK,mew=.5,label=n)
             for n,c in colors.items()]
    fig.legend(handles=handles,loc="lower center",bbox_to_anchor=(.5,.065),ncols=3)
    fig.text(.5,.035,"Marker size scales with country land area.",fontsize=6.8,color=MUTE,ha="center")
    save(fig,"figS6_credit_scatter")


if __name__ == "__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output",type=Path,default=mc.FIG/"si")
    parser.add_argument("--dpi",type=int,default=600)
    parser.add_argument("--dpi-hires",type=int,default=1200)
    parser.add_argument("--figures",type=int,nargs="+",default=range(1,7))
    args=parser.parse_args()
    OUTPUT,DPI,DPI_HIRES=args.output,args.dpi,args.dpi_hires
    (OUTPUT/"hires").mkdir(parents=True,exist_ok=True)
    functions=[lag,oco2,asian_flux,fire,credit_maps,credit_scatter]
    for n in args.figures:
        functions[n-1]()
