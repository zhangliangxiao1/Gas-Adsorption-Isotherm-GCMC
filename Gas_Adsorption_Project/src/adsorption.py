"""Reproducible isotherm analysis and educational lattice GCMC."""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.optimize import least_squares
from scipy.interpolate import PchipInterpolator
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[1]
FIG = ROOT / 'results/figures'
MET = ROOT / 'results/metrics'
R = 8.314462618  # J/(mol K)
TEMPS = [293, 313, 333]
GASES = ['CO2', 'N2', 'O2']

def save(fig, name):
    FIG.mkdir(parents=True, exist_ok=True)
    fig.tight_layout()
    fig.savefig(FIG / (name + '.png'), dpi=160, bbox_inches='tight')
    return fig

def load_data():
    raw = pd.read_csv(ROOT / 'data/raw/jaschik_2020_tables_1_3.csv')
    assert len(raw) == 272 and not raw.isna().any().any()
    assert (raw[['pressure_bar','uptake_mol_kg']] >= 0).all().all()
    assert set(raw.gas) == set(GASES) and set(raw.temperature_K) == set(TEMPS)
    raw['uptake_mmol_g'] = raw.uptake_mol_kg  # exactly equivalent units
    # Rounded duplicate pressure points (including adsorption/desorption) are averaged.
    data = raw.groupby(['gas','adsorbent','temperature_K','pressure_bar'],as_index=False).agg(
        uptake_mmol_g=('uptake_mmol_g','mean'), n_measurements=('uptake_mmol_g','size'),
        uptake_sd=('uptake_mmol_g','std'))
    data['split'] = 'train'
    for _,g in data.groupby(['gas','temperature_K']):
        positive = g[g.pressure_bar > 0].sort_values('pressure_bar')
        data.loc[positive.index[2::5], 'split'] = 'test'
    (ROOT/'data/processed').mkdir(exist_ok=True)
    data.to_csv(ROOT/'data/processed/isotherms.csv',index=False)
    return raw, data

def plot_data(raw):
    fig,axes = plt.subplots(1,3,figsize=(12,3.8))
    for ax,gas in zip(axes,GASES):
        for t in TEMPS:
            g=raw[(raw.gas==gas)&(raw.temperature_K==t)]
            ax.scatter(g.pressure_bar,g.uptake_mmol_g,s=13,label=f'{t} K')
        ax.set(title=gas,xlabel='Pressure (bar)',ylabel='Uptake (mmol/g)');ax.legend()
    return save(fig,'01_experimental_isotherms')

def langmuir(p,qmax,b):
    x=b*np.asarray(p); return qmax*x/(1+x)

def freundlich(p,K,m):
    return K*np.asarray(p)**m  # m=1/n_F

def sips(p,qmax,b,n):
    x=(b*np.asarray(p))**n; return qmax*x/(1+x)

MODELS={'Langmuir':(langmuir,['qmax','b']), 'Freundlich':(freundlich,['K','m']), 'Sips':(sips,['qmax','b','n'])}

def fit_model(name,p,q):
    p=np.asarray(p);q=np.asarray(q); fun, names=MODELS[name]; qpeak=max(q)
    # Fit log-parameters to enforce positivity. Multiple starts reduce local-minimum risk.
    if name=='Freundlich':
        lower=[1e-8,.05];upper=[1e4,3.]; starts=[[qpeak,m] for m in [.3,.7,1.]]
    else:
        lower=[1e-6,1e-8];upper=[1e3,1e6]; starts=[[qpeak*f,b] for f in [1.1,3.,20.] for b in [.05,1.,30.]]
        if name=='Sips':
            lower+=[.05];upper+=[3.];starts=[s+[n] for s in starts for n in [.5,1.]]
    lo,hi=np.log(lower),np.log(upper)
    fits=[least_squares(lambda x:fun(p,*np.exp(x))-q,np.clip(np.log(s),lo+1e-8,hi-1e-8),bounds=(lo,hi),max_nfev=2000) for s in starts]
    best=min(fits,key=lambda f: np.dot(f.fun,f.fun))
    pars=np.exp(best.x)
    if not best.success: raise RuntimeError(f'{name} fit did not converge')
    cond=float(np.linalg.cond(best.jac))
    at_bound=bool(np.any(np.minimum(best.x-lo,hi-best.x)<1e-3))
    return pars,cond,at_bound

def metrics(y,pred):
    y=np.asarray(y);e=np.asarray(pred)-y
    ss=np.sum((y-y.mean())**2)
    return dict(RMSE=np.sqrt(np.mean(e**2)),MAE=np.mean(abs(e)),R2=1-np.sum(e**2)/ss if ss>0 else np.nan,Bias=e.mean())

def analyze_fits(data):
    fitrows=[];predrows=[];models={}
    for (gas,t),g in data.groupby(['gas','temperature_K']):
        train=g[g.split=='train']; test=g[g.split=='test']
        for name,(fun,parnames) in MODELS.items():
            pars,cond,bound=fit_model(name,train.pressure_bar,train.uptake_mmol_g)
            models[(gas,t,name)]=pars
            row=dict(gas=gas,temperature_K=t,model=name,n_train=len(train),n_test=len(test),jacobian_condition=cond,at_bound=bound)
            row.update(dict(zip(parnames,pars)))
            for split,subset in [('train',train),('test',test)]:
                yhat=fun(subset.pressure_bar,*pars)
                row.update({split+'_'+k:v for k,v in metrics(subset.uptake_mmol_g,yhat).items()})
                for (_,r),yh in zip(subset.iterrows(),yhat):
                    predrows.append(dict(gas=gas,temperature_K=t,model=name,split=split,pressure_bar=r.pressure_bar,observed=r.uptake_mmol_g,predicted=yh,residual=yh-r.uptake_mmol_g))
            fitrows.append(row)
    fits=pd.DataFrame(fitrows);preds=pd.DataFrame(predrows)
    fits.to_csv(MET/'fit_metrics.csv',index=False);preds.to_csv(MET/'predictions.csv',index=False)
    # Pressure-band diagnostic uses relative position in each experimental pressure range.
    preds['band']=pd.cut(preds.pressure_bar/preds.groupby(['gas','temperature_K']).pressure_bar.transform('max'),[-.001,.1,.5,1.00001],labels=['low (<=10%)','mid (10-50%)','high (>50%)'])
    bands=[]
    for keys,g in preds[preds.split=='test'].groupby(['gas','temperature_K','model','band'],observed=True):
        bands.append(dict(zip(['gas','temperature_K','model','band'],keys),n=len(g),**metrics(g.observed,g.predicted)))
    pd.DataFrame(bands).to_csv(MET/'pressure_band_metrics.csv',index=False)
    fig,axes=plt.subplots(3,3,figsize=(12,10))
    for i,gas in enumerate(GASES):
        for j,t in enumerate(TEMPS):
            ax=axes[i,j];g=data[(data.gas==gas)&(data.temperature_K==t)]
            for split,marker in [('train','o'),('test','x')]:
                d=g[g.split==split];ax.scatter(d.pressure_bar,d.uptake_mmol_g,s=18,marker=marker,label=split)
            p=np.linspace(0,g.pressure_bar.max(),250)
            for name,(fun,_) in MODELS.items(): ax.plot(p,fun(p,*models[(gas,t,name)]),label=name,lw=1.3)
            ax.set(title=f'{gas} | {t} K',xlabel='Pressure (bar)',ylabel='Uptake (mmol/g)')
            if i==0 and j==0: ax.legend(fontsize=7)
    save(fig,'02_model_fits');plt.close(fig)
    fig,axes=plt.subplots(1,3,figsize=(12,3.6))
    for ax,t in zip(axes,TEMPS):
        for name in MODELS:
            g=preds[(preds.gas=='CO2')&(preds.temperature_K==t)&(preds.model==name)&(preds.split=='test')]
            ax.scatter(g.pressure_bar,g.residual,label=name,s=20)
        ax.axhline(0,color='gray',lw=1);ax.set(title=f'CO2 {t} K',xlabel='Pressure (bar)',ylabel='Prediction - observation (mmol/g)');ax.legend(fontsize=7)
    save(fig,'03_test_residuals');plt.close(fig)
    # One-at-a-time parameter sensitivity: +/-10% from the trained CO2 313 K Sips fit.
    p=np.geomspace(.004,1,100); pars=models[('CO2',313,'Sips')];base=sips(p,*pars)
    fig,axes=plt.subplots(1,3,figsize=(11,3.5));sens=[]
    for i,(ax,key) in enumerate(zip(axes,MODELS['Sips'][1])):
        ax.plot(p,base,label='baseline')
        for factor in [.9,1.1]:
            trial=pars.copy();trial[i]*=factor; y=sips(p,*trial)
            ax.plot(p,y,label=f'{factor-1:+.0%}');sens.append(dict(parameter=key,factor=factor,mean_abs_change=np.mean(abs(y-base))))
        ax.set(xscale='log',title=key,xlabel='Pressure (bar)',ylabel='Uptake (mmol/g)');ax.legend()
    save(fig,'04_parameter_sensitivity');plt.close(fig)
    pd.DataFrame(sens).to_csv(MET/'parameter_sensitivity.csv',index=False)
    return fits,preds,models

def heat_analysis(data,models):
    # Invert measured CO2 isotherms on their overlapping, positive uptake range.
    interpolators={}; limits=[]
    for t in TEMPS:
        g=data[(data.gas=='CO2')&(data.temperature_K==t)&(data.pressure_bar>0)].sort_values('pressure_bar')
        q=g.uptake_mmol_g.to_numpy();p=g.pressure_bar.to_numpy()
        # Discard locally non-increasing points to ensure an invertible interpolation.
        keep=np.r_[True,q[1:]>np.maximum.accumulate(q)[:-1]]
        q,p=q[keep],p[keep];interpolators[t]=PchipInterpolator(q,np.log(p),extrapolate=False);limits.append((q.min(),q.max()))
    lo=max(x[0] for x in limits);hi=min(x[1] for x in limits)
    qs=np.linspace(lo+.03,hi-.03,25);rows=[];x=1/np.array(TEMPS)
    for q in qs:
        lp=np.array([interpolators[t](q).item() for t in TEMPS]); slope,intercept=np.polyfit(x,lp,1)
        r2=metrics(lp,slope*x+intercept)['R2']
        # Sensitivity: inverse Sips fit where all T support this uptake within observed p range.
        ps=[]
        for t in TEMPS:
            qm,b,n=models[('CO2',t,'Sips')]
            pp=(q/(qm-q))**(1/n)/b if q<qm else np.nan
            g=data[(data.gas=='CO2')&(data.temperature_K==t)&(data.pressure_bar>0)]
            ps.append(pp if g.pressure_bar.min()<=pp<=g.pressure_bar.max() else np.nan)
        fit_heat=-R*np.polyfit(x,np.log(ps),1)[0]/1000 if np.isfinite(ps).all() else np.nan
        rows.append(dict(uptake_mmol_g=q,Qst_kJ_mol=-R*slope/1000,regression_R2=r2,Qst_sips_kJ_mol=fit_heat,**{f'pressure_{t}K_bar':np.exp(v) for t,v in zip(TEMPS,lp)}))
    heat=pd.DataFrame(rows);heat.to_csv(MET/'isosteric_heat.csv',index=False)
    fig,ax=plt.subplots(figsize=(6,4));ax.plot(qs,heat.Qst_kJ_mol,'o-',label='PCHIP of measured data');ax.plot(qs,heat.Qst_sips_kJ_mol,'--',label='Sips sensitivity');ax.set(xlabel='Uptake (mmol/g)',ylabel='Isosteric heat (kJ/mol)',title='CO2 | three-temperature estimate');ax.legend();save(fig,'05_isosteric_heat');plt.close(fig)
    # Single-component uptake comparison, not mixture selectivity.
    rows=[]
    for t in TEMPS:
        for p in [.1,.5,.9]:
            vals={gas:float(sips(p,*models[(gas,t,'Sips')])) for gas in GASES}
            rows.append(dict(temperature_K=t,pressure_bar=p,**vals,CO2_N2_pure_uptake_ratio=vals['CO2']/vals['N2']))
    pd.DataFrame(rows).to_csv(MET/'pure_gas_comparison.csv',index=False)
    return heat

def lj(r,epsilon,sigma):
    x=sigma/np.asarray(r);return 4*epsilon*(x**12-x**6)

def coulomb(r_nm,q1,q2):
    return 138.935456*q1*q2/np.asarray(r_nm)  # kJ/mol, charges in e, vacuum

def potentials():
    fig,axes=plt.subplots(1,2,figsize=(9,3.7));r=np.linspace(.28,1.2,400)
    for e in [.5,1,1.5]:axes[0].plot(r,lj(r,e,.35),label=f'epsilon={e}')
    axes[0].set(ylim=(-2,6),xlabel='Distance (nm)',ylabel='Energy (kJ/mol)',title='Illustrative Lennard-Jones');axes[0].legend()
    for q in [-.3,0,.3]:axes[1].plot(r,coulomb(r,.5,q),label=f'q2={q} e')
    axes[1].set(xlabel='Distance (nm)',ylabel='Energy (kJ/mol)',title='Illustrative Coulomb pair');axes[1].legend();save(fig,'06_interaction_potentials');plt.close(fig)
    return fig

def lattice_gcmc(z, seed=42, sites=128, steps=80000, burn=16000, thin=16):
    """Symmetric random-site flip: empty insertion min(1,z), occupied deletion min(1,1/z).
    z is dimensionless activity including binding energy. No spatial interactions.
    """
    if z<=0 or steps<=burn or sites<1: raise ValueError('invalid simulation settings')
    rng=np.random.default_rng(seed);state=np.zeros(sites,dtype=bool);n=0;counts=[];accept=0
    indices=rng.integers(sites,size=steps); uniforms=rng.random(steps)
    pin=min(1.,z);pout=min(1.,1/z)
    for i,(site,u) in enumerate(zip(indices,uniforms)):
        if state[site]:
            if u<pout:state[site]=False;n-=1;accept+=1
        elif u<pin:state[site]=True;n+=1;accept+=1
        if i>=burn and (i-burn)%thin==0:counts.append(n)
    return np.asarray(counts),accept/steps

def b_temperature(T,b_ref=2.,energy_kJ_mol=20.,T_ref=313.):
    # Positive binding energy magnitude; b increases when T decreases.
    return b_ref*np.exp(energy_kJ_mol*1000/R*(1/T-1/T_ref))

def gcmc_analysis():
    pressures=np.geomspace(.01,5,11);rows=[]; trace=None
    for t in TEMPS:
        for j,p in enumerate(pressures):
            z=b_temperature(t)*p;theory=z/(1+z);means=[];ses=[];acc=[];variances=[]
            for k in range(3):
                counts,a=lattice_gcmc(z,seed=2026+1000*t+10*j+k)
                frac=counts/128; blocks=frac.reshape(20,-1).mean(axis=1)
                means.append(frac.mean());ses.append(blocks.std(ddof=1)/np.sqrt(len(blocks)));acc.append(a);variances.append(counts.var(ddof=1))
                if t==313 and j==5 and k==0:trace=frac.copy()
            rows.append(dict(temperature_K=t,pressure_bar=p,activity=z,theory=theory,mc_mean=np.mean(means),block_SE=np.sqrt(np.sum(np.array(ses)**2))/3,replicate_SE=np.std(means,ddof=1)/np.sqrt(3),acceptance=np.mean(acc),variance_N=np.mean(variances),theory_variance_N=128*theory*(1-theory)))
    df=pd.DataFrame(rows);df['abs_error']=abs(df.mc_mean-df.theory);df.to_csv(MET/'gcmc_validation.csv',index=False)
    fig,ax=plt.subplots(figsize=(7,4.2))
    for t in TEMPS:
        g=df[df.temperature_K==t];line=ax.plot(g.pressure_bar,g.theory,label=f'{t} K theory')[0]
        ax.errorbar(g.pressure_bar,g.mc_mean,yerr=2*g.block_SE,fmt='o',ms=4,color=line.get_color(),capsize=2)
    ax.set(xscale='log',xlabel='Pressure (bar)',ylabel='Fraction of occupied sites',title='Lattice GCMC vs. exact independent-site solution');ax.legend();save(fig,'07_gcmc_validation');plt.close(fig)
    fig,ax=plt.subplots(figsize=(7,3.5));ax.plot(trace,lw=.6,alpha=.7,label='Post-burn samples');ax.axhline(df[(df.temperature_K==313)].iloc[5].theory,color='black',ls='--',label='Exact mean');ax.set(xlabel='Saved sample index',ylabel='Occupied fraction',title='Example equilibrium trace');ax.legend();save(fig,'08_gcmc_trace');plt.close(fig)
    return df

def run_all():
    MET.mkdir(parents=True,exist_ok=True)
    raw,data=load_data();plt.close(plot_data(raw));fits,preds,models=analyze_fits(data);heat=heat_analysis(data,models);potentials();mc=gcmc_analysis()
    assert len(fits)==27 and len(mc)==33 and mc.abs_error.max()<.025
    print(f'Raw observations: {len(raw)}; unique-pressure rows: {len(data)}')
    print(fits[fits.gas=='CO2'][['temperature_K','model','test_RMSE','test_R2']].to_string(index=False))
    print(f'Qst range: {heat.Qst_kJ_mol.min():.3f}–{heat.Qst_kJ_mol.max():.3f} kJ/mol')
    print(f'GCMC mean absolute occupancy error: {mc.abs_error.mean():.6f}; max: {mc.abs_error.max():.6f}')
    return raw,data,fits,heat,mc
