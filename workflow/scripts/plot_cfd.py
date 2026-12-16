"""Run without arguments for the preview, or pass a full Rule 07 site_relationships.tsv.gz."""
import sys
from pathlib import Path
import matplotlib.pyplot as plt
import pandas as pd
import numpy as np

folder = Path(__file__).resolve().parent
thresholds = pd.read_table(folder/'threshold_summary.tsv')
bins = pd.read_table(folder/'delta_bins.tsv')
import pdb.set_trace()
# Count each qualifying pair once. An alignment can occur in several pairs.
def alternative_counts(files):
    counts = np.zeros(3, dtype=int)
    histogram = np.zeros(80, dtype=int)
    cols = ['relationship', 'is_design_source_ref', 'delta_CFD']
    for file in files:
        for rows in pd.read_table(file, usecols=cols, chunksize=250000):
            match = rows.relationship == 'syntenic_within_tolerance'
            delta = rows.loc[match & (rows.is_design_source_ref == False), 'delta_CFD']
            if not delta.between(-1, 1).all():
                raise ValueError('Invalid CFD difference')
            counts += [(delta < 0).sum(), (delta == 0).sum(), (delta > 0).sum()]
            histogram += np.histogram(delta[delta != 0], bins=80, range=(-1,1))[0]
    assert histogram.sum() == counts[0] + counts[2]
    return counts, histogram

preview = len(sys.argv) == 1
if preview:
    counts = pd.read_table(folder/'preview_counts.tsv')['pairs'].to_numpy()
else:
    counts, histogram = alternative_counts([sys.argv[1]])
    edges = np.linspace(-1, 1, 81)
    pd.DataFrame(dict(left=edges[:-1], right=edges[1:], nonzero_pairs=histogram)).to_csv(
        'alternative_bins.tsv', sep='\t', index=False, float_format='%.3f')
    pd.DataFrame({'change':['lower','equal','higher'],'pairs':counts}).to_csv(
        'alternative_counts.tsv', sep='\t', index=False)

ink, grey, blue, green, red = '#153044','#496174','#24638c','#047b70','#c55327'
plt.rcParams.update({'font.size':11,'text.color':ink,'axes.labelcolor':ink,
                     'xtick.color':ink,'ytick.color':ink,'pdf.fonttype':42,'svg.fonttype':'none'})
fig, axes = plt.subplot_mosaic([['A','B'],['C','C']],figsize=(12,8.3))
fig.subplots_adjust(left=.083,right=.973,bottom=.122,top=.85,hspace=1.04,wspace=.28)

def heading(ax, title, subtitle):
    ax.text(0,1.39,title,transform=ax.transAxes,fontsize=15,weight='bold')
    ax.text(0,1.23,subtitle,transform=ax.transAxes,fontsize=10.4,color=grey)
    ax.set_yscale('log')
    ax.set_axisbelow(True)
    ax.grid(axis='y',color='#dae4e8')
    ax.spines[['left','top','right']].set_visible(False)
    ax.tick_params(which='both',length=0,pad=7)
    ax.minorticks_off()

# A. Convert cumulative counts to four mutually exclusive score intervals.
a=axes['A']
heading(a,'A   CFD across retained hits','All alignments, including original and alternative targets')
x=np.arange(4)
for col,offset,color,genome in [('ref_sites',-.19,blue,'ISO1'),('qry_sites',.19,green,'BL54591')]:
    totals=thresholds[col].to_numpy()
    values=-np.diff(totals,append=0)
    assert sum(values)==totals[0]
    a.bar(x+offset,values,width=.355,color=color,label=f'{genome}  ({totals[0]:,})')
a.set_xticks(x,['[0, 0.2)','[0.2, 0.5)','[0.5, 0.8)','[0.8, 1]'])
a.set_xlabel('CFD score interval',labelpad=7)
a.set_ylabel('Hits (log scale)')
a.set_ylim(1e5,1.3e7)
a.legend(loc='lower left',bbox_to_anchor=(0,1),ncol=2,frameon=False,fontsize=9.6,borderaxespad=0,handlelength=1.2)

# B. Exact zero is its own bar. Only guides with a counterpart contribute.
b=axes['B']
total=bins['count'].sum()
heading(b,'B   CFD at the design locus',f'{total:,} guides with a detected BL54591 counterpart')
negative=bins[bins.left<0]
b.bar((negative.left+negative.right)/2,negative['count'],width=.023,
      color=np.where(negative.right<=-.5,red,blue))
b.bar(0,bins.iloc[-1]['count'],width=.022,color=green)
b.set_ylim(1e3,1.4e7)
b.set_xlim(-1.02,.035)
b.set_xticks([-1,-.75,-.5,-.25,0])
b.set_xlabel('ΔCFD  (BL54591 − ISO1)',labelpad=7)
b.set_ylabel('Guides (log scale)')
b.axvline(-.5,ls='--',color=grey,lw=.9)
b.text(-.98,1.85e6,f"{negative.loc[negative.right<=-.5,'count'].sum()/total:.2%} fell ≥ 0.5",weight='bold',color=red)
b.text(-.04,1.85e6,f"{bins.iloc[-1]['count']/total:.2%} unchanged",ha='right',weight='bold',color=green)

# C. These are site pairs, not distinct guides. Score increases are possible.
c=axes['C']
heading(c,'C   CFD at matched alternative sites',f'{counts.sum():,} qualifying pairs with an alternative ISO1 hit')
if preview:
    c.text(1,1.39,'PREVIEW   /   TWO TABLE EXCERPTS',transform=c.transAxes,ha='right',
           fontsize=10,weight='bold',color='#943c18',bbox=dict(fc='#fff1e6',ec='none',pad=6))
    c.bar(range(3),counts,color=[red,grey,green],width=.53)
    c.set_ylim(.5,max(counts)*3)
    c.set_xlim(-.5,2.5)
    c.set_xticks(range(3),['Lower in BL54591  (Δ < 0)','Unchanged  (Δ = 0)','Higher in BL54591  (Δ > 0)'])
    c.set_ylabel('Pairs (log scale)')
    for i,v in enumerate(counts):
        c.text(i,max(v,.5)*1.22,f'{v:,}',ha='center',weight='bold',fontsize=13)
else:
    centers = (edges[:-1]+edges[1:])/2
    c.bar(centers,histogram,width=.021,color=np.where(centers<0,red,green))
    c.bar(0,counts[1],width=.009,color=grey)
    c.set_xlim(-1.02,1.02)
    c.set_ylim(.5,max(1,max(counts))*2)
    c.set_ylabel('Pairs (log scale)')
    c.set_xlabel('ΔCFD  (BL54591 − ISO1)')
    for x, label, count, color in zip([.16,.5,.84],['Lower','Unchanged','Higher'],counts,[red,grey,green]):
        c.text(x,1.06,f'{label}  {count:,}',ha='center',transform=c.transAxes,color=color,weight='bold')
note='Panel C uses two small excerpts. The counts cannot estimate genome-wide frequencies.' if preview else 'Panel C counts qualifying relationships. A hit with several partners contributes multiple pairs.'
fig.text(.083,.035,note,color=grey,fontsize=11)
stem='CFD_preview' if preview else 'CFD_figure'
for ext in ['pdf','png','svg']:
    fig.savefig(stem+'.'+ext,dpi=180)
