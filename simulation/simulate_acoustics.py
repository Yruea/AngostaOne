"""Linear 1-D electroacoustic starting model for Angosta One revision 0.2.
Inputs: actual complex acoustic source, source impedance, electrical impedance,
and fixture load/transfer. The --demo mode only tests geometry; no driver data.
Time convention exp(+j omega t); SI acoustic impedances Pa*s/m^3.
"""
from pathlib import Path
import argparse
import csv
import json
import math
import numpy as np
from scipy.special import jve
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE=Path(__file__).resolve().parent
GEOMETRY=json.loads((HERE/"acoustic_geometry.json").read_text())
RHO=1.204
C0=343.0
ETA=1.825e-5
GAMMA=1.4
PR=0.71
PREF=20e-6

def area(radius_mm):
    return np.pi*(radius_mm*1e-3)**2

def circular_tube(f, length_mm, radius_mm):
    """Kirchhoff rigid circular tube model including viscosity and thermal loss.
    Returns pressure/volume-flow ABCD matrix, positive flow downstream.
    """
    omega=2*np.pi*f
    r=radius_mm*1e-3
    kv=(1-1j)*r*np.sqrt(omega*RHO/(2*ETA))
    kt=kv*np.sqrt(PR)
    fv=2*jve(1,kv)/(kv*jve(0,kv))
    ft=2*jve(1,kt)/(kt*jve(0,kt))
    rho=RHO/(1-fv)
    compress=(1+(GAMMA-1)*ft)/(RHO*C0**2)
    k=omega*np.sqrt(rho*compress)
    z=np.sqrt(rho/compress)/area(radius_mm)
    kl=k*length_mm*1e-3
    a=np.cos(kl)
    s=1j*np.sin(kl)
    return np.stack([a,z*s,s/z,a],axis=-1).reshape(-1,2,2)

def branch_matrix(f,name):
    p=GEOMETRY["source_plenums"][name]
    if name=="BA":
        m=circular_tube(f,p["length_mm"],p["bore_mm"]/2)
    else:
        # Segmented-area approximation of the CAD cone; no abrupt-end correction.
        m=np.broadcast_to(np.eye(2,dtype=complex),(len(f),2,2)).copy()
        delta=p["length_mm"]/10
        for i in range(10):
            r=p["inlet_radius_mm"]+(p["outlet_radius_mm"]-p["inlet_radius_mm"])*(i+.5)/10
            m=m@circular_tube(f,delta,r)
    branch=GEOMETRY["branches"][name]
    return m@circular_tube(f,branch["length_mm"],branch["bore_mm"]/2)

def read_curve(path,f,columns):
    data=np.genfromtxt(path,delimiter=",",names=True)
    if data.ndim==0 or len(data)<3:
        raise ValueError(f"{path}: at least three real data rows are required.")
    freqs=np.asarray(data["frequency_hz"])
    if np.any(~np.isfinite(freqs)) or np.any(np.diff(freqs)<=0) or freqs[0]>f[0] or freqs[-1]<f[-1]:
        raise ValueError(f"{path}: sorted finite frequency range must cover {f[0]}–{f[-1]} Hz without extrapolation.")
    result=[]
    for real,imag in columns:
        re=data[real];im=data[imag]
        if not np.all(np.isfinite(re)) or not np.all(np.isfinite(im)):
            raise ValueError(f"{path}: missing complex data for {real}, {imag}.")
        result.append(np.interp(np.log(f),np.log(freqs),re)+1j*np.interp(np.log(f),np.log(freqs),im))
    return result

def electrical(f,z,config):
    """Illustrative passive branches; values provided by user, never assumed."""
    w=2*np.pi*f
    if config["source_resistance_ohm"] is None:
        raise ValueError("Specify the actual source resistance.")
    zsrc=float(config["source_resistance_ohm"])
    if zsrc<0 or not np.isfinite(zsrc): raise ValueError("Invalid source resistance")
    input_z={}; ratios={}
    for name in ("DD","BA","PZT"):
        c=config["branches"][name]
        r=c["series_r_ohm"]
        if r is None or not np.isfinite(float(r)) or float(r)<0:
            raise ValueError(f"{name}: select a nonnegative series resistance.")
        zseries=np.full(len(f),float(r),dtype=complex)
        cap=c["series_c_f"]
        if cap is not None:
            if not np.isfinite(cap) or cap<=0: raise ValueError("Capacitance must be positive or null (bypass)")
            zseries+=1/(1j*w*cap)
        damping=c["shunt_r_ohm"]
        zl=z[name]
        if damping is not None:
            if not np.isfinite(damping) or damping<=0: raise ValueError("Shunt resistance must be positive or null")
            zl=1/(1/zl+1/damping)
        input_z[name]=zseries+zl
        ratios[name]=zl/input_z[name]
    total=1/sum(1/val for val in input_z.values())
    vin=total/(total+zsrc)
    return {n:vin*ratios[n] for n in ratios},total

def solve(f,pressures,sources,load,transfer,matrices=None):
    """Parallel acoustic branches into a common nozzle and termination.
    Each source is a Thevenin pressure generator with series acoustic impedance.
    """
    noz=GEOMETRY["nozzle"]
    nozzle=circular_tube(f,noz["length_mm"],noz["bore_mm"]/2)
    a,b,c,d=nozzle[:,0,0],nozzle[:,0,1],nozzle[:,1,0],nozzle[:,1,1]
    zin=(a*load+b)/(c*load+d)
    # Compact-junction compliance only; full 3D FEM required at high frequency.
    common_volume=GEOMETRY["junction_volume_mm3_approx"]*1e-9
    y_junction=1j*2*np.pi*f*common_volume/(RHO*C0**2)
    numerator=np.zeros(len(f),complex)
    denominator=1/zin+y_junction
    for name in ("DD","BA","PZT"):
        m=matrices[name] if matrices is not None else branch_matrix(f,name)
        a,b,c,d=m[:,0,0],m[:,0,1],m[:,1,0],m[:,1,1]
        zs=sources[name]
        numerator+=pressures[name]/(b+zs*d)
        denominator+=(a+zs*c)/(b+zs*d)
    junction=numerator/denominator
    return junction/(nozzle[:,0,0]+nozzle[:,0,1]/load)*transfer

def db(h):
    return 20*np.log10(np.maximum(np.abs(h),1e-20))
def write_csv(path,columns):
    with path.open("w",newline="") as file:
        writer=csv.writer(file);writer.writerow(columns.keys());writer.writerows(zip(*columns.values()))

def demo(out):
    f=np.geomspace(20,24000,1500)
    matrices={n:branch_matrix(f,n) for n in ("DD","BA","PZT")}
    # Matched hypothetical acoustic source impedance at each port and nozzle.
    sources={n:np.full(f.shape,RHO*C0/area(GEOMETRY["boundary_faces"][n]["radius_mm"])) for n in matrices}
    load=np.full(f.shape,RHO*C0/area(1.9))
    fig,ax=plt.subplots(figsize=(9,5))
    columns={"frequency_hz":f}
    for n in matrices:
        p={k:np.ones_like(f) if k==n else np.zeros_like(f) for k in matrices}
        h=solve(f,p,sources,load,np.ones_like(f),matrices)
        columns[n+"_transfer_dB"]=db(h)
        columns[n+"_phase_deg"]=np.unwrap(np.angle(h))*180/np.pi
        ax.semilogx(f,db(h),label=n)
    ax.set(xlabel="Frequency (Hz)",ylabel="Pressure transfer (dB re 1 Pa source)",title="GEOMETRY-ONLY DEMO — idealized matched sources and termination")
    ax.legend();ax.grid(True,which="both",alpha=.2)
    fig.text(.5,.015,"No driver measurements, crossover, or realistic ear load. This is not Angosta One's predicted frequency response.",ha="center",fontsize=8)
    fig.tight_layout(rect=(0,.04,1,1));fig.savefig(out/"geometry_only_demo.png",dpi=170);plt.close(fig)
    write_csv(out/"geometry_only_demo.csv",columns)

def time_response(f,h,out):
    # Construct a band-limited complex spectrum: zero outside supported range,
    # tapered edges. Do not invent a DC response or out-of-band phase.
    fs=96000; n=131072
    bins=np.fft.rfftfreq(n,1/fs)
    valid=(bins>=f[0])&(bins<=f[-1])
    spec=np.zeros(len(bins),complex)
    g=bins[valid]
    re=np.interp(g,f,h.real);im=np.interp(g,f,h.imag)
    fade_low=np.clip((g-f[0])/(max(20,f[0]*.5)),0,1)
    fade_hi=np.clip((f[-1]-g)/(f[-1]*.10),0,1)
    taper=np.sin(np.pi/2*fade_low)**2*np.sin(np.pi/2*fade_hi)**2
    spec[valid]=(re+1j*im)*taper
    impulse=np.fft.irfft(spec,n)
    # Peak-centered view; explicit band-limiting precludes literal DC step.
    peak=int(np.argmax(np.abs(impulse)))
    samples=np.arange(-int(.004*fs),int(.025*fs))
    view=impulse[(peak+samples)%n]
    step=np.cumsum(view)
    t=samples/fs*1000
    write_csv(out/"time_response.csv",{"time_ms_relative_to_impulse_peak":t,"bandlimited_impulse":view,"bandlimited_step":step})
    fig,axes=plt.subplots(2,1,figsize=(9,6))
    axes[0].plot(t,view);axes[0].set(ylabel="Impulse (Pa/V, discrete)",xlabel="Time relative to peak (ms)")
    axes[1].plot(t,step);axes[1].set(ylabel="Band-limited step (Pa/V)",xlabel="Time relative to peak (ms)")
    for ax in axes:ax.grid(alpha=.2)
    fig.suptitle("Predicted band-limited impulse and step response")
    fig.tight_layout();fig.savefig(out/"time_response.png",dpi=170);plt.close(fig)
    # Windowed tail spectrum, referenced to t0 for each frequency.
    # A fixed window ends after 16 ms; delayed windows start progressively later.
    ff=np.fft.rfftfreq(8192,1/fs)
    times=np.arange(0,8.01,.2)
    spectra=[]
    for start in times:
        start_i=int(start*fs/1000)
        end_i=int(16*fs/1000)
        seg=impulse[(peak+np.arange(start_i,end_i))%n].copy()
        ramp=min(len(seg)//4,int(.12*fs/1000))
        if ramp>0:
            seg[:ramp]*=np.linspace(0,1,ramp)
            seg[-ramp:]*=np.linspace(1,0,ramp)
        spectra.append(np.abs(np.fft.rfft(seg,n=8192)))
    spectra=np.array(spectra)
    rel=20*np.log10(np.maximum(spectra,1e-20)/np.maximum(spectra[0],1e-20))
    valid=(ff>=max(100,f[0]))&(ff<=f[-1]*.9)
    fig,ax=plt.subplots(figsize=(9,5))
    pcm=ax.pcolormesh(ff[valid],times,np.clip(rel[:,valid],-50,6),shading="auto",cmap="viridis",vmin=-50,vmax=6)
    ax.set_xscale("log");ax.set(xlabel="Frequency (Hz)",ylabel="Window start after peak (ms)",title="Predicted spectral tail decay (relative to first window)")
    fig.colorbar(pcm,ax=ax,label="Relative level (dB)");fig.tight_layout();fig.savefig(out/"spectral_decay.png",dpi=170);plt.close(fig)

def run_real(config_path,out,solver=None,nfreq=3000,model_name="linear 1D with thermoviscous tube losses"):
    cfg=json.loads(config_path.read_text())
    f=np.geomspace(float(cfg["frequency_min_hz"]),float(cfg["frequency_max_hz"]),nfreq)
    if f[0]<=0 or f[-1]<=f[0] or f[0]>1000 or f[-1]<1000: raise ValueError("Invalid band; include 1 kHz as the normalization reference.")
    if f[-1]>=48000: raise ValueError("The configured output sample rate requires a band below 48 kHz.")
    if cfg["fixture_id"] not in ("IEC60318-4","TYPE4.3_5128","OTHER"):
        raise ValueError("Select an actual fixture ID.")
    source_path=lambda p: (config_path.parent/p)
    pressures={};sources={};electrical_z={}
    for name in ("DD","BA","PZT"):
        driver=cfg["branches"][name]
        if not driver["data_file"]:raise ValueError(f"Select actual complex source dataset for {name}.")
        p,zs,ze=read_curve(source_path(driver["data_file"]),f,[("pressure_pa_per_v_real","pressure_pa_per_v_imag"),("source_z_ac_real","source_z_ac_imag"),("electrical_z_ohm_real","electrical_z_ohm_imag")])
        if np.any(zs.real<0) or np.any(ze.real<0):raise ValueError(f"{name}: check passive impedance sign convention.")
        pressures[name]=p;sources[name]=zs;electrical_z[name]=ze
    if not cfg["fixture_data_file"]: raise ValueError("Supply actual fixture acoustic load and microphone transfer.")
    load,transfer=read_curve(source_path(cfg["fixture_data_file"]),f,[("load_z_ac_real","load_z_ac_imag"),("mic_pressure_transfer_real","mic_pressure_transfer_imag")])
    if np.any(load.real<0) or np.any(np.abs(load)==0):raise ValueError("Invalid fixture impedance")
    drive,zin=electrical(f,electrical_z,cfg)
    pressures={n:p*drive[n] for n,p in pressures.items()}
    if solver is None:
        matrices={n:branch_matrix(f,n) for n in pressures}
        h=solve(f,pressures,sources,load,transfer,matrices)
        p_muted=dict(pressures);p_muted["PZT"]=np.zeros_like(f)
        control=solve(f,p_muted,sources,load,transfer,matrices)
    else:
        h,control=solver(f,pressures,sources,load,transfer)
    if not (np.all(np.isfinite(h)) and np.all(np.isfinite(control))):
        raise ValueError("Nonfinite response; inspect source impedances and fixture data.")
    spl=db(h/PREF);muted=db(control/PREF)
    ref=float(np.interp(1000,f,spl))
    metrics={"fixture":cfg["fixture_id"],"reference_level":"1 kHz", "source_voltage":"1 Vrms", "model":model_name+", source data supplied by user","frequency_samples":nfreq}
    fig,ax=plt.subplots(figsize=(10,6));ax.semilogx(f,spl,label="3 driver simulation")
    ax.semilogx(f,muted,label="Piezo source muted; same passive loads",ls="--")
    if cfg["fixture_id"]=="IEC60318-4" and f[0]<=100 and f[-1]>=10000:
        target=np.genfromtxt(HERE/"Harman-IE-2019-AutoEq.csv",delimiter=",",names=True)
        tf=target["frequency"];td=target["raw"]
        sample=np.geomspace(100,10000,401)
        measured=np.interp(np.log(sample),np.log(f),spl)
        target_db=np.interp(np.log(sample),np.log(tf),td)
        target_ref=np.interp(np.log(1000),np.log(tf),td)
        delta=(measured-ref)-(target_db-target_ref)
        metrics["Harman_IE_2019_RMS_error_dB_100Hz_10kHz"]=float(np.sqrt(np.mean(delta**2)))
        ax.semilogx(sample,target_db-target_ref+ref,label="Harman IE 2019 (AutoEq; aligned 1 kHz)",color="black",alpha=.65)
    if cfg["fixture_id"]=="TYPE4.3_5128" and f[0]<=15000 and f[-1]>=20000:
        sample=np.geomspace(15000,20000,201)
        full=np.interp(np.log(sample),np.log(f),spl)
        off=np.interp(np.log(sample),np.log(f),muted)
        metrics["15_20kHz_mean_level_relative_1kHz_dB"]=float(np.mean(full-ref))
        metrics["15_20kHz_mean_piezo_enabled_minus_muted_dB"]=float(np.mean(full-off))
        metrics["15_20kHz_min_relative_1kHz_dB"]=float(np.min(full-ref))
        metrics["15_20kHz_fraction_within_10dB_below_1kHz"]=float(np.mean(full-ref>=-10))
    ax.set(xlabel="Frequency (Hz)",ylabel="Predicted SPL (dB re 20 μPa, 1 Vrms input)",title="Angosta One linear simulation — supplied source and fixture data")
    ax.legend();ax.grid(True,which="both",alpha=.2);fig.tight_layout();fig.savefig(out/"frequency_response.png",dpi=170);plt.close(fig)
    write_csv(out/"frequency_response.csv",{"frequency_hz":f,"spl_dB":spl,"piezo_muted_spl_dB":muted,"phase_deg":np.unwrap(np.angle(h))*180/np.pi,"input_impedance_real_ohm":zin.real,"input_impedance_imag_ohm":zin.imag,"pressure_real_pa_per_v":h.real,"pressure_imag_pa_per_v":h.imag})
    (out/"metrics.json").write_text(json.dumps(metrics,indent=2)+"\n")
    if nfreq>=2000:
        time_response(f,h,out)

if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--demo",action="store_true")
    parser.add_argument("--config",type=Path)
    parser.add_argument("--output",type=Path,default=HERE/"simulation_results")
    args=parser.parse_args()
    if bool(args.demo)==bool(args.config):parser.error("choose --demo or --config <file>")
    args.output.mkdir(parents=True,exist_ok=True)
    if args.demo:demo(args.output)
    else:run_real(args.config,args.output)
