"""Collect old and new values of every rerun result"""
import pandas as pd,os,re
B='WORKDIR/'; V=[v for v in 'abcd']; rows=[]
def add(block,name,f,src):
    r=dict(block=block,result=name)
    for v in V:
        try: r[v]=f(B+f'work/runs/{v}/'+src)
        except Exception as e: r[v]=None
    rows.append(r)
rd=pd.read_csv
for i,l in ((0,'published dates'),(1,'corrected UT')):
    for k,n in (('RR','RR, day within +-1 day of a test'),('p_chi2','chi2 p'),('p_mann_whitney','Mann-Whitney p'),('p_day_shuffle','day-shuffle p'),('p_block30','block-30 p'),('p_block60','block-60 p'),('p_block90','block-90 p'),('p_calendar_shift','calendar-shift p'),('RR 1 day after','RR 1 day after'),('p 1 day after','p 1 day after'),('RR 2 days after','RR 2 days after'),('p 2 days after','p 2 days after')): add('nuclear, '+l,n,lambda f,i=i,k=k:rd(f)[k][i],'repo/results/nuclear_rerun_tests.csv')
    for k in ('p_local_band_2_15d','p_local_band_2_30d','p_shift_5_60d','p_chi2_window_0_to_plus2_posthoc'): add('nuclear, '+l,k,lambda f,i=i,k=k:rd(f)[k][i],'repo/results/nuclear_rerun_sensitivity.csv')
lab=('published (SVO) dates','corrected UT dates')
add('nuclear, night-of dates','RR',lambda f:rd(f).set_index('timestamps').RR.filter(like='local evening').iloc[0],'repo/results/nuclear_rerun_sensitivity.csv'); add('nuclear, night-of dates','chi2 p',lambda f:rd(f).set_index('timestamps').p_chi2.filter(like='local evening').iloc[0],'repo/results/nuclear_rerun_sensitivity.csv')
for i,l in ((0,'published dates'),(1,'corrected UT')):
    for m in ('GLM NB alpha=1 (statsmodels default), window+UFOCAT+moon+cloud+precip','NB alpha estimated, window+UFOCAT+moon+cloud+precip','NB alpha estimated, window+UFOCAT+moon+NOAA cloud+precip','NB alpha estimated, window only','GLM NB alpha=1, window only'):
        for k in ('IRR','p'): add('neg. binomial, '+l,m+': '+k,lambda f,i=i,m=m,k=k:(lambda d:d[d.timestamps.str.startswith(lab[i])&(d['sample']=='all')&(d.model==m)][k].iloc[0])(rd(f)),'repo/results/nuclear_rerun_nb.csv')
    add('neg. binomial, '+l,'IRR alpha=1 calendar-shift p',lambda f,i=i:rd(f).p_calendar_shift[i],'repo/results/nuclear_rerun_nb_circular.csv')
for i,l in ((0,'published times'),(1,'corrected')):
    for k in ('observed_in_umbra','ratio_obs_over_null','p_deficit_one_sided'): add('umbra GEO, rotation null, '+l,k,lambda f,i=i,k=k:rd(f)[k][i],'repo/results/shadow_test.csv')
for d in ('published','corrected'):
    for n in (0,1,3,5):
        for k in ('mean_count_ratio','p_alpha_est','removed'): add('concentration, '+d,f'top {n} window plates out: {k}',lambda f,d=d,n=n,k=k:(lambda q:q[(q.dates==d)&(q.top_window_plates_removed==n)][k].iloc[0])(rd(f)),'repo/results/concentration_count_drops.csv')
    for k in ('lopo_p_min','lopo_p_max','window_days_dropped_to_lose_p05','window_days_dropped_to_RR1','gini_per_plate','top5_plates_share_all','top5_plates_share_window'): add('concentration, '+d,k,lambda f,d=d,k=k:rd(f).set_index('dates')[k][d],'repo/results/concentration_summary.csv')
for v_ in ('abs_glat','vi_SAO','year','moon_alt_mid','seeing','exp','local_mid_h_wrapped','sun_alt_mid','moon_illum','field_alt_mid','grade','pid36'):
    add('plate properties (Spearman)',v_+' rho',lambda f,x=v_:rd(f).set_index('variable').spearman_rho[x],'repo/results/plate_property_spearman.csv'); add('plate properties (Spearman)',v_+' Holm p',lambda f,x=v_:rd(f).set_index('variable').holm_p[x],'repo/results/plate_property_spearman.csv')
for i,l in ((0,'published'),(1,'corrected')):
    for k in ('ratio_raw','p_raw','ratio_adjusted','p_adjusted'): add('plate regression on window, '+l,k,lambda f,i=i,k=k:rd(f)[k][i],'repo/results/plate_window_regression.csv')
    for k in ('Kp_OR_per_unit','Kp_p','Kp_OR_per_unit_yearFE','Kp_p_yearFE','CA_trend_p'): add('Kp, '+l,k,lambda f,i=i,k=k:rd(f)[k][i],'repo/results/kp_year_check.csv')
for t,e in (('t_old','start'),('t_repo','start'),('t_repo','mid')):
    for k in ('T_sh','ratio','deficit_pct','z_poisson','z_plate_boot','within_plate_ratio','p_platewide_perm'): add(f'umbra GEO, pooled (Villarroel test), {t} {e}, SVO control',k,lambda f,t=t,e=e,k=k:(lambda q:q[(q.times==t)&(q.epoch==e)&(q.control=='C')][k].iloc[0])(rd(f)),'repo/results/shadow_recheck/pooled_shadow_pilot_repo.csv')
A=[500,1000,2000,3500,5000,7500,10000,15000,20200,25000,30000,35786,45000,60000,80000,100000,150000,200000]
for s in ('full','cut'):
    for a in A:
        for k in ('T_sh','ratio','p_swap_any'): add(f'umbra by altitude, {s}',f'{a} km {k}',lambda f,s=s,a=a,k=k:(lambda q:q[(q.geo=='t_repo_mid')&(q['sample']==s)&(q.prob_min==0)&(q.alt_km==a)][k].iloc[0])(rd(f)),'r3/BC_altitude_prob.csv')
    for g in ('t_repo_mid','t_old_mid'): add(f'umbra by altitude, {s}',f'global p 18 altitudes, max-z, {g}',lambda f,s=s,g=g:(lambda q:q[(q.geo==g)&(q['sample']==s)&(q.swap=='any')].p_global_18alt_allprob.iloc[0])(rd(f)),'r3/BC_global_p.csv')
for s,b in (('full','none'),('full','30 *'),('region','none'),('region','25 *')):
    for k in ('p_global_maxz','p_global_minp','bonferroni18'): add(f'round 4 swaps, {s}, RA bin {b}',k,lambda f,s=s,b=b,k=k:(lambda q:q[(q.moved=='in')&(q['sample']==s)&(q.ra_bin==b)][k].iloc[0])(rd(f)),'r4/global_p.csv')
    for a in (15000,20200,35786):
        for k in ('ratio_to_swap_mean','p'): add(f'round 4 swaps, {s}, RA bin {b}',f'{a} km {k}',lambda f,s=s,b=b,a=a,k=k:(lambda q:q[(q.moved=='in')&(q['sample']==s)&(q.ra_bin==b)&(q.alt_km==a)][k].iloc[0])(rd(f)),'r4/swaps_by_ra_bin.csv')
for s,a in (('full',15000),('full',35786),('region',15000),('region',20200),('region',35786)):
    for k in ('ratio_corrected','p_deficit'):
        for fn in ('min','max'): add(f'round 4 same RA, {s} {a} km',k+' '+fn,lambda f,s=s,a=a,k=k,fn=fn:getattr((lambda q:q[(q.moved=='in')&(q['sample']==s)&(q.alt_km==a)][k])(rd(f)),fn)(),'r4/same_ra.csv')
for d in ('published','corrected'):
    for k in ('ratio','p_perm','p_MWU','p_shift'): add('probability-weighted nuclear test (2026), '+d,k,lambda f,d=d,k=k:(lambda q:q[(q.plates=='strict plates')&(q.dates==d)&(q.tests=='US as shipped')][k].iloc[0])(rd(f)),'r3/E_nuclear_probweighted.csv')
for k in ('maxz_8x18',): add('region thresholds','RA 25: minp_8x18',lambda f:(lambda q:q[(q.ra_bin.astype(str)=='25')&(q.moved=='in')].minp_8x18.iloc[0])(rd(f)),'r4/region_thresholds_global.csv')
D=pd.DataFrame(rows)
isn=lambda x:isinstance(x,(int,float)) and x==x
def crossed(r):
    a=r['a']; n=[r[v] for v in 'bcd' if isn(r[v])]
    if not isn(a) or not n: return ''
    if ('p' in re.split(r'[ _:]',r.result) or 'p_' in r.result) and any((x<.05)!=(a<.05) for x in n): return 'p crosses 0.05'
    if ('ratio' in r.result.lower() or 'IRR' in r.result or 'RR' in r.result) and ' p' not in r.result and any((x<1)!=(a<1) for x in n): return 'crosses 1'
    return ''
D['crosses']=D.apply(crossed,axis=1); D.to_csv(B+'old_vs_new_all.csv',index=False,float_format='%.5g')
if __name__=='__main__':
    pd.set_option('display.width',250); pd.set_option('display.max_colwidth',75); print(D.to_string(float_format=lambda x:'%.4g'%x)); print(D.isna().sum().to_dict())
