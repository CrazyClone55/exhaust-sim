/* ---------------- EngineLab Upgrade 1: 0-D finite cylinder chamber ----------
   Mirror of exhaustsim/cylinder0d.py (source_model = "cylinder0d", default).
   ONE-WAY coupling: the port sits at the mean port state of the operating
   point (p_port = P_ATM + p_back*load), never at a live network pressure.
   720 deg single-zone cycle: IVC -> isentropic compression -> Wiebe burn ->
   expansion to EVO -> exhaust valve event with bidirectional compressible
   isentropic nozzle flow (choked + subcritical), sub-stepped at
   ETA_CFL * V/(a A_eff) with a pressure-limited exchange clamp -> EVC -> IVC
   isentropic recompression, residual gas carried into the next cycle
   (guarded Aitken fixed point).  Constants are tagged in cylinder0d.py. */
const C0D = {
  LHV: 43.0e6, BURN_A: 5.0, BURN_M: 2.0, BURN_DUR: 55.0, SOC: 0.0,
  THETA_IVC: 588.0, T_WALL: 500.0, WOSCHNI_C: 3.26, WOSCHNI_V: 2.28,
  ETA_COMB: 0.38, ETA_CFL: 0.04, NSUB_MAX: 400, NCYC: 14, RES_TOL: 2e-4,
  NCOMP: 2.0, NEXP: 80, NLIFT: 801
};
function c0dWiebeDx(th){
  const z=Math.max((th-C0D.SOC)/C0D.BURN_DUR,0);
  if(z<=0) return 0;
  const a=C0D.BURN_A, m=C0D.BURN_M;
  return a*(m+1)*Math.pow(z,m)/C0D.BURN_DUR*Math.exp(-a*Math.pow(z,m+1));
}
function exhaustPulseCyl0d(e,rpm,load){
  const gamma=GAMMA, R=R_AIR, cv=R/(gamma-1), cp=gamma*cv;
  rpm=Math.max(rpm,100);
  const omega=rpm*2*Math.PI/60;
  const ap=Math.PI*e.bore*e.bore/4, vd=ap*e.stroke, vc=vd/(e.cr-1);
  const rc=e.stroke/2, lc=e.rod_ratio*e.stroke, l2=lc*lc;
  const ve=veAt(e,rpm);
  const p_port=P_ATM+e.p_back_bar*1e5*load;
  const fl=Math.min(Math.max(load,0),1);
  const f_load=e.idle_load_floor+(1-e.idle_load_floor)*Math.pow(fl,0.85);
  const m_fresh=f_load*ve*density(P_ATM,e.T_intake)*vd*e.fuel_ratio;
  const fr=e.fuel_ratio, da_per_fuel=1/(fr-1);
  let phi_o,phi_c,dur;
  if(e.vanos_center.length && e.dur_seat>0){
    const rc0=interp1(e.vanos_center.map(q=>q[0]),e.vanos_center.map(q=>q[1]),rpm);
    const c00=e.vanos_center[0][1];
    const rpm_blend=0.85*Math.min(Math.max((rpm-1200)/3300,0),1);
    const f_v=Math.min(Math.max(load*1.25,rpm_blend),1.0);
    const cc=c00+(rc0-c00)*f_v;
    phi_o=360-cc-0.5*e.dur_seat; phi_c=360-cc+0.5*e.dur_seat; dur=e.dur_seat;
  } else { phi_o=180-e.evo_btdc; phi_c=360+e.evc_atdc; dur=phi_c-phi_o; }
  const dphi=e.dphi;
  const n_ev=Math.ceil(dur/dphi)+1, dphi_e=dur/(n_ev-1);
  const liftFn=camLiftFn(e,dur);
  const NT1=C0D.NLIFT-1, lift_tab=new Float64Array(C0D.NLIFT);
  for(let i=0;i<C0D.NLIFT;i++) lift_tab[i]=e.ev_lift*liftFn(i/NT1);
  const curtain=e.n_ev*Math.PI*e.ev_diam, port_area=Math.PI*e.ev_port_d*e.ev_port_d/4;
  const cdv=e.cd;
  const areaAt=th=>{
    const u=(th-phi_o)/dur;
    if(u<=0.0||u>=1.0) return 0.0;
    const x=u*NT1; let i=Math.floor(x); if(i>=NT1) i=NT1-1;
    const L=lift_tab[i]+(x-i)*(lift_tab[i+1]-lift_tab[i]);
    let a=curtain*L; if(a>port_area) a=port_area;
    return a*cdv;
  };
  const volDvol=thDeg=>{
    const th=(((thDeg%360)+360)%360)*Math.PI/180;
    const sn=Math.sin(th), cs=Math.cos(th);
    const q=Math.sqrt(l2-rc*sn*rc*sn);
    const V=vc+ap*((rc+lc)-(rc*cs+q));
    const ds=-rc*sn-rc*rc*sn*cs/q;
    return [V,-ap*ds];
  };
  const V_ivc=volDvol(C0D.THETA_IVC)[0], V_evc=volDvol(phi_c)[0];
  const rcrit=Math.pow(2/(gamma+1),gamma/(gamma-1));
  const psi_ch=Math.sqrt(gamma)*Math.pow(2/(gamma+1),(gamma+1)/(2*(gamma-1)));
  const noz=(p_up,T_up,p_dn,A)=>{
    let r=p_dn/p_up;
    if(r<1e-6) r=1e-6; else if(r>1.0) r=1.0;
    const psi=(r<=rcrit)?psi_ch:Math.sqrt(2*gamma/(gamma-1)*(Math.pow(r,2/gamma)-Math.pow(r,(gamma+1)/gamma)));
    return A*p_up/Math.sqrt(R*T_up)*psi;
  };
  const nA=Math.max(Math.ceil((720-C0D.THETA_IVC)/C0D.NCOMP),8);
  const dA=(720-C0D.THETA_IVC)/nA;
  const nExp=C0D.NEXP;
  // state
  let m_res=0.0, T_res=e.T_intake, T_port=e.T_intake;
  const histM=[], histT=[];
  let mdot=null, mdot_out=null, mdot_in=null, T_evc=0, m_evo=0, T_evo=0, p_evo=0;
  let n_iter=0;
  for(let it=0; it<C0D.NCYC; it++){
    n_iter=it+1;
    const m_trap=m_fresh+m_res;
    let ma=m_fresh/fr, mf=m_fresh*(1-1/fr), mb=m_res;
    let T=(m_fresh*e.T_intake+m_res*T_res)/m_trap;
    // ---- closed: IVC -> TDC ----
    let th=C0D.THETA_IVC;
    for(let k=0;k<nA;k++){
      const th_m=th+0.5*dA, dt=dA*Math.PI/180/omega;
      let m=ma+mf+mb;
      let vd1=volDvol(th);
      let dU=-(m*R*T/vd1[0])*vd1[1]*omega;
      const k1T=dU/(m*cv);
      const T1=T+0.5*dt*k1T;
      vd1=volDvol(th_m);
      dU=-(m*R*T1/vd1[0])*vd1[1]*omega;
      T=Math.max(T+dt*dU/(m*cv),80.0);
      th+=dA;
    }
    // ---- closed: TDC -> EVO (burn + expansion) ----
    const mf_soc=mf, q_tot=mf_soc*C0D.LHV*C0D.ETA_COMB, fac=omega*180/Math.PI;
    th=0.0;
    for(let k=0;k<nExp;k++){
      const th_n=(k+1)/nExp*phi_o, dth=th_n-th, dt=dth*Math.PI/180/omega, th_m=0.5*(th+th_n);
      let m=ma+mf+mb;
      let vd1=volDvol(th);
      let p=m*R*T/vd1[0];
      let qr=c0dWiebeDx(th)*fac;
      let dU=-p*vd1[1]*omega+q_tot*qr;
      const s_b=mf_soc*qr;
      const dma1=-s_b*da_per_fuel, dmf1=-s_b, dmb1=s_b+s_b*da_per_fuel;
      const dT1=(dU-cv*T*(dma1+dmf1+dmb1))/(m*cv);
      const ma_m=ma+0.5*dt*dma1, mf_m=mf+0.5*dt*dmf1, mb_m=mb+0.5*dt*dmb1;
      const T_m=Math.max(T+0.5*dt*dT1,80.0);
      const m_m=ma_m+mf_m+mb_m;
      vd1=volDvol(th_m);
      p=m_m*R*T_m/vd1[0];
      qr=c0dWiebeDx(th_m)*fac;
      dU=-p*vd1[1]*omega+q_tot*qr;
      const s_b2=mf_soc*qr;
      const dma2=-s_b2*da_per_fuel, dmf2=-s_b2, dmb2=s_b2+s_b2*da_per_fuel;
      const dT2=(dU-cv*T_m*(dma2+dmf2+dmb2))/(m_m*cv);
      ma+=dt*dma2; mf+=dt*dmf2; mb+=dt*dmb2;
      T=Math.max(T+dt*dT2,80.0);
      th=th_n;
    }
    m_evo=ma+mf+mb; T_evo=T;
    const V_evo=volDvol(phi_o)[0];
    p_evo=m_evo*R*T_evo/V_evo;
    const fax=ma/m_evo, ffx=mf/m_evo, fbx=mb/m_evo;
    // ---- exhaust valve event ----
    mdot=new Float64Array(n_ev); mdot_out=new Float64Array(n_ev); mdot_in=new Float64Array(n_ev);
    let th2=phi_o, w_out_sum=0.0, T_port_sum=0.0;
    let a_snd=Math.sqrt(gamma*R*Math.max(T,200.0));
    for(let k=0;k<n_ev-1;k++){
      const th_end=phi_o+(k+1)*dphi_e;
      const A_k=Math.max(areaAt(th2),areaAt(th_end));
      let nsub=1;
      if(A_k>1e-12){
        const V_k=volDvol(0.5*(th2+th_end))[0];
        const tau=V_k/(a_snd*A_k);
        nsub=Math.ceil(((th_end-th2)*Math.PI/180/omega)/(C0D.ETA_CFL*tau));
        if(nsub<1) nsub=1; else if(nsub>C0D.NSUB_MAX) nsub=C0D.NSUB_MAX;
      }
      const dth=(th_end-th2)/nsub, dt=dth*Math.PI/180/omega;
      let acc_o=0.0, acc_i=0.0, acc_t=0.0, acc_mt=0.0;
      for(let s=0;s<nsub;s++){
        let m=ma+mf+mb;
        let vd1=volDvol(th2);
        let p=m*R*T/vd1[0];
        const ma0=ma, mf0=mf, mb0=mb, T0=T, p0=p;
        let A=areaAt(th2);
        let md_o=0.0, md_i=0.0;
        if(p>p_port){ if(A>0) md_o=noz(p,T,p_port,A); }
        else { if(A>0) md_i=noz(p_port,T_port,p,A); }
        let dU=-p*vd1[1]*omega+md_i*cp*T_port-md_o*cp*T;
        let r1=-md_o/m;
        let a1=md_i*fax+r1*ma, f1=md_i*ffx+r1*mf, b1=md_i*fbx+r1*mb;
        let T1=(dU-cv*T*(md_i-md_o))/(m*cv);
        const ma_m=ma+0.5*dt*a1, mf_m=mf+0.5*dt*f1, mb_m=mb+0.5*dt*b1;
        const T_m=Math.max(T+0.5*dt*T1,80.0);
        const m_m=ma_m+mf_m+mb_m;
        const thm=th2+0.5*dth;
        vd1=volDvol(thm);
        p=m_m*R*T_m/vd1[0];
        A=areaAt(thm);
        md_o=0.0; md_i=0.0;
        if(p>p_port){ if(A>0) md_o=noz(p,T_m,p_port,A); }
        else { if(A>0) md_i=noz(p_port,T_port,p,A); }
        dU=-p*vd1[1]*omega+md_i*cp*T_port-md_o*cp*T_m;
        const r2=-md_o/m_m;
        ma+=dt*(md_i*fax+r2*ma_m);
        mf+=dt*(md_i*ffx+r2*mf_m);
        mb+=dt*(md_i*fbx+r2*mb_m);
        T=Math.max(T+dt*(dU-cv*T_m*(md_i-md_o))/(m_m*cv),80.0);
        th2+=dth;
        // pressure-limited exchange (see cylinder0d.py)
        if(A_k>1e-12){
          const V1=volDvol(th2)[0];
          const m1=ma+mf+mb;
          const p1=m1*R*T/V1;
          const m0=ma0+mf0+mb0;
          const crossed=(md_o>0.0&&p1<p_port)||(md_i>0.0&&p1>p_port);
          if(crossed&&Math.abs(p0-p1)>1e-9){
            let f=(p0-p_port)/(p0-p1);
            if(f<0.0) f=0.0; else if(f>1.0) f=1.0;
            const Tf=T0+f*(T-T0);
            const mf_tot=m0+f*(m1-m0);
            const m_eq=p_port*V1/(R*Tf);
            const sc=m_eq/mf_tot;
            ma=(ma0+f*(ma-ma0))*sc;
            mf=(mf0+f*(mf-mf0))*sc;
            mb=(mb0+f*(mb-mb0))*sc;
            T=Tf;
            const net=m_eq-m0;
            if(net>=0.0){ md_i=net/dt; md_o=0.0; } else { md_o=-net/dt; md_i=0.0; }
          }
        }
        acc_o+=md_o*dt; acc_i+=md_i*dt; acc_t+=dt; acc_mt+=md_o*dt*T;
        a_snd=Math.sqrt(gamma*R*Math.max(T,200.0));
      }
      mdot[k+1]=(acc_o-acc_i)/acc_t;
      mdot_out[k+1]=acc_o/acc_t;
      mdot_in[k+1]=acc_i/acc_t;
      T_port_sum+=acc_mt;
      w_out_sum+=acc_o;
    }
    mdot[0]=mdot[1]; mdot[n_ev-1]=mdot[n_ev-2];
    mdot_out[0]=mdot_out[1]; mdot_out[n_ev-1]=mdot_out[n_ev-2];
    mdot_in[0]=mdot_in[1]; mdot_in[n_ev-1]=mdot_in[n_ev-2];
    T_port=T_evo;
    // ---- EVC -> IVC recompression ----
    const m_res_new=ma+mf+mb;
    const T_res_new=T*Math.pow(V_evc/V_ivc,gamma-1.0);
    T_evc=T;
    histM.push(m_res_new); histT.push(T_res_new);
    const d_m=Math.abs(m_res_new-m_res)/Math.max(m_fresh,1e-12);
    m_res=m_res_new; T_res=T_res_new;
    if(it>0&&d_m<C0D.RES_TOL) break;
    if(histM.length>=3){
      const n=histM.length;
      const x0=histM[n-3], x1=histM[n-2], x2=histM[n-1];
      const d1=x1-x0, d2=x2-x1, den=d2-d1;
      if(Math.abs(den)>0.0){
        const m_acc=x0-d1*d1/den;
        const e1=histT[n-2]-histT[n-3], e2=histT[n-1]-histT[n-2], denT=e2-e1;
        const T_acc=(Math.abs(denT)>1e-12)?histT[n-3]-e1*e1/denT:histT[n-1];
        if(m_acc>=0.0&&m_acc<=0.5*m_fresh&&T_acc>=250.0&&T_acc<=1500.0&&
           Math.abs(m_acc-x2)<=2.0*Math.abs(d2)+1e-12&&
           Math.abs(T_acc-histT[n-1])<=2.0*Math.abs(e2)+1e-9){
          m_res=m_acc; T_res=T_acc;
        }
      }
    }
  }
  const phi=new Float64Array(n_ev);
  for(let k=0;k<n_ev;k++) phi[k]=phi_o+dphi_e*k;
  let mass=0.0; for(let k=0;k<n_ev;k++) mass+=mdot[k];
  mass=mass*(dphi_e*Math.PI/180)/omega;
  const rho_port=density(p_port,T_port);
  const mode=e.source_flow??"clip";
  const udot=new Float64Array(n_ev);
  for(let k=0;k<n_ev;k++){
    const m_ac=(mode==="net")?mdot[k]:(mode==="out")?mdot_out[k]:Math.max(mdot[k],0.0);
    udot[k]=m_ac/rho_port;
  }
  return {phi,mdot,mdot_out,mdot_in,udot,mass_cycle:mass,T_port,p_port,rho_port,ve,
          dphi:dphi_e,n_iter,p_evo,T_evo};
}
