exec(compile((__import__('pathlib').Path('<local>/fig5-inner-20261007')/'plot_figures.py').read_text(encoding='utf8').split('# Explanatory cross-sections')[0],str(__file__),'exec'))
s=pd.read_csv(OUT/'simulation_events.csv')
base=json.loads((HERE/'figure-catalog-base.json').read_text(encoding='utf8'))
for letter,metric,ylab,title,stem in [('g','angle','Angle difference (°)','Minimum-area plane: orientation mismatch','g_simulation_angle'),('h','percentile','Area percentile (%)','Minimum-area plane: area ranking','h_simulation_area_percentile')]:
    f=canvas(letter,title)
    for j,(gp,col) in enumerate(zip(ORDER,colors)):
        ax=f.add_axes([.14+j*.212,.26,.175,.51]);frame(ax);g=s[s.plot_group==gp]
        a='angle_a_deg' if metric=='angle' else 'percentile_a';b='angle_c_deg' if metric=='angle' else 'percentile_c'
        for _,r in g.iterrows():ax.plot([1,2],[r[a],r[b]],color='#B0B0B0',alpha=.55,lw=.4,zorder=0)
        for x,c in [(1,a),(2,b)]:distribution(ax,g[c],x,col,'o' if gp=='MP_no' else '^',width=.55)
        ax.set(xlim=(.5,2.5),ylim=(-2,94 if metric=='angle' else 105),yticks=[0,30,60,90] if metric=='angle' else [0,25,50,75,100],xticks=[1,2],xticklabels=['Cell C','Wall C'])
        ax.tick_params(axis='x',labelsize=7.2);ax.set_title(['No inner cell','Inner cell formed','Upper','Lower'][j],fontsize=7.7,pad=24)
        count(ax,1.5,len(g),g.specimen.nunique(),y=1.035)
        if j==0:ax.set_ylabel(ylab)
        else:ax.tick_params(left=False,labelleft=False);ax.spines['left'].set_visible(False)
    f.text(.33,.155,'Marchantia',ha='center',fontstyle='italic');f.text(.754,.155,'Arabidopsis',ha='center',fontstyle='italic')
    f.text(.55,.083,'Cell C: mother-cell centroid    Wall C: division-wall centroid',ha='center',fontsize=7.5)
    notes='Osada table4_data.xlsx (flat-plane analysis, 37 x 37 candidate directions), paired within each event. Cell C: candidate planes constrained through the reconstructed mother volume centroid. Wall C: candidates constrained through the centroid of the observed division-wall mesh. This is not Cellular Potts optimization and does not optimize curved surfaces. Type1/type2 are not separate plotted groups. Primary panels harmonize confirmed mappings to current inner-cell labels, and split Arabidopsis by independently verified upper/lower tier. 97 unique mapped events: Marchantia no-inner 52/9 embryos, inner-forming 15/7, Arabidopsis upper 14/4, lower 16/4. Five unmapped records are retained outside this matched-cohort panel; three duplicate identities with differing source results use the explicit curated inner/outer-pair version, with node-ID versions retained as sensitivity. See simulation_record_audit.csv and simulation_sensitivity.csv. These data are a subset distinct from the 142-event geometric analysis, so sample counts are shown separately. '
    notes+=('Acute orientation difference in degrees between observed division-plane orientation and the minimum-area candidate flat plane; 0 means aligned.' if metric=='angle' else 'Percentile of the observed-orientation candidate area among the candidate plane areas, from the source table. Low percentiles mean relatively low area. The ranking is conditional on each constraint point; comparisons do not imply identical absolute candidate areas.')
    save(f,stem,title,notes)
(HERE/'figure-catalog.json').write_text(json.dumps(base+catalog,ensure_ascii=False,indent=2),encoding='utf8')
print('Full catalog:',len(base+catalog),'panels')
