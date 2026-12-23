"""Strong scaling of NR100M MPI from timings.csv."""
import csv
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator, PercentFormatter

with open('timings.csv') as src:
    rows=[{k:float(x) for k,x in r.items()} for r in csv.DictReader(src)]
nodes=[int(r['nodes']) for r in rows]
assert nodes==[1,2,4,8]
pal={'ink':'#142d46','grey':'#53697D','line':'#D6E1EA','wall':'#223654','lsh':'#167776','final':'#B24C16'}
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':11,'text.color':pal['ink'],'xtick.color':pal['grey'],'ytick.color':pal['grey'],'axes.labelcolor':pal['grey']})
fig,axes=plt.subplots(1,2,figsize=(11.2,5.6),dpi=175)
fig.subplots_adjust(left=.076,right=.976,bottom=.164,top=.705,wspace=.24)
fig.text(.05,.916,'RabbitYClust P18   /   NR100M strong scaling',weight='bold',size=18)
fig.text(.05,.852,'NC-E   •   s = 0.50   •   cov = 0.80   •   2 MPI ranks × 24 physical cores per node   •   one run per size',color=pal['grey'],size=11.2)
for ax in axes:
    ax.spines[['top','right','left']].set_visible(False)
    ax.spines['bottom'].set_color(pal['line'])
    ax.grid(axis='y',color='#E2EAF0',linewidth=.9)
    ax.set_axisbelow(True)
    ax.tick_params(length=0,pad=8)
    ax.set_xlabel('Nodes',labelpad=7)
ax,eff=axes
a=ax.plot(nodes,nodes,color='#8799AC',lw=1.5,ls=(0,(4,4)),label='Ideal')[0]
eff.axhline(100,color='#8799AC',lw=1.5,ls=(0,(4,4)))
for key,name,col,m in [('lsh_s','LSH','lsh','s'),('final_s','Final clustering','final','^'),('wall_s','End to end','wall','o')]:
    scale=[rows[0][key]/r[key] for r in rows]
    pct=[100*s/n for n,s in zip(nodes,scale)]
    style=dict(color=pal[col],label=name,lw=2.5 if col=='wall' else 1.9,marker=m,ms=7,markeredgecolor='white',markeredgewidth=1)
    ax.plot(nodes,scale,**style)
    eff.plot(range(4),pct,**style)
    for axis,x,y,mark in [(ax,8,scale[-1],f'{scale[-1]:.2f}×'),(eff,3,pct[-1],f'{pct[-1]:.1f}%')]:
        axis.annotate(mark,(x,y),xytext=(8,0),textcoords='offset points',ha='left',va='center',size=10.5,weight='bold',color=pal[col])
ax.set_title('Speedup vs. one node',loc='left',size=12,weight='bold',pad=12)
ax.set(xlim=(.55,9.52),ylim=(0,8.5),xticks=nodes,yticks=[0,2,4,6,8])
eff.set_title('Parallel efficiency',loc='left',size=12,weight='bold',pad=12)
eff.set(xlim=(-.20,3.71),ylim=(0,max(110,eff.get_ylim()[1])),xticks=range(4),xticklabels=nodes)
eff.yaxis.set_major_locator(MaxNLocator(nbins=6,steps=[1,2,5,10]))
eff.yaxis.set_major_formatter(PercentFormatter(100))
handles,labels=ax.get_legend_handles_labels()
fig.legend(handles[::-1],labels[::-1],loc='center left',bbox_to_anchor=(.04,.803),ncol=4,frameon=False,fontsize=10)
fig.savefig('strong-scaling.png',facecolor='white')
