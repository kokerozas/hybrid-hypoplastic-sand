function [Lep,Nep,Hep,z_dot, l_dot, Se, dE,p,FF,dZZ,d_strain2,l_dot2] = hyp_stif(y,parms,deps)
%
% HYP_STIF: tensors L and N of the hypoplastic law, with the ramp of the mobilized friction
% angle, the fabric and the semifluidized state, and the rates of the internal variables.
%
% Compression negative in sig and deps, as in von Wolffersdorff (1996), Niemunis & Herle
% (1997) and Liao et al. (2022); p = -tr(sig)/3 > 0 (inv_s). The drivers work in the
% laboratory convention (compression positive) and map the state with espejo_estado.m.
%

M=[1,  0,  0,  0,  0,  0
   0,  1,  0,  0,  0,  0
   0,  0,  1,  0,  0,  0
   0,  0,  0,  2,  0,  0
   0,  0,  0,  0,  2,  0
   0,  0,  0,  0,  0,  2];

I=[1,  0,  0,  0,     0,     0
   0,  1,  0,  0,     0,     0
   0,  0,  1,  0,     0,     0 
   0,  0,  0,  0.5,   0,     0
   0,  0,  0,  0,     0.5,   0
   0,  0,  0,  0,     0,   0.5];

kron_delta=[1,  1,  1,  0,  0,  0];

ny = max(size(y));
sig = y(7:12,1);
DD  = y(1:6,1);
qint = y(13:ny,1);

% fabric tensor z
zint = y(20:25,1);
% variable l of the semifluidized state
lint = y(26,1);
% l stays in [0,1] (Barrero et al. 2020, p. 378). A trial substep of the Runge-Kutta scheme may
% step outside and be rejected by the error control, so this is a warning, shown once per session.
persistent l_dominio_avisado
if (lint < -1e-9 || lint > 1 + 1e-9) && isempty(l_dominio_avisado)
    l_dominio_avisado = true;
    warning('hyp_stif:l_dominio', 'hyp_stif: l = %.6g outside [0,1] (Barrero et al. 2020, p. 378). Reduce err_tol.', lint);
end
lint2= y(31,1);


% auxiliary variable y(29) (not used by the published model)
Zdd = y(29,1);

% add cohesion
sig = sig - kron_delta'*parms(17)/tand(parms(4));  % cohesion c = parms(17): shifts sig by -c/tan(phi_c) I (compression negative)

e=qint(1);
[p,qdev,z]   = inv_s(sig);
[dev,des,de] = inv_e(deps);
[DDv,DDs,~]  = inv_e(DD);
[Dv,Ds,~]    = inv_e(deps);

T=sig;
T_str=T/(-3*p);  % normalized stress T_hat = T/tr(T), tr(T) = -3p
T_star = sig+p*kron_delta';  % deviator: sig - tr(sig)/3 I = sig + p I
T_str_star = T_str-kron_delta'/3;  % deviator of T_hat

[p_str,qdev_str,z_str] = inv_s(-T_str);  % invariants of T_hat (inv_s takes the stress of the model)

TT_str=stress_mult(T_str,T_str);
TT=stress_mult(T_str_star,T_str_star);
TTT=stress_mult(TT,T_str_star);

Tstarnorm = sqrt(T_star'*M*T_star);  % norm of the deviator
Tstrstarnorm = sqrt(T_str_star'*M*T_str_star);  % norm of the deviator of T_hat

phic        = parms(4)/180*3.14159265358979;
hs       	= parms(5);
nparam     	= parms(6);
ed0 		= parms(7);
ec0	     	= parms(8);
ei0	   	    = parms(9);
alpha	   	= parms(10);
bphi	   	= parms(11);  % ramp b_phi of the mobilized friction angle

tanpsi=sqrt(3.)*Tstrstarnorm;
TTtrace=stress_trace(TT);
if stress_trace(TT)==0
  TTtrace=0.0000000000000001;
end
%% barotropy, pycnotropy and volumetric factors

cos3theta=-sqrt(6.)*stress_trace(TTT)/(TTtrace^1.5);

% mobilized friction angle: from (1 - b_phi) phi_c to phi_c as eps_mon = y(30) grows
phic = phic*( (1-bphi) + bphi*y(30,1));


% limiting void ratios e_i, e_c, e_d
expe=-1*(3*p/hs)^nparam;
ei=ei0*exp(expe);
ec=ec0*exp(expe);
ed=ed0*exp(expe);


r = sqrt(T_star'*M*T_star)/p;

% factor I_pe
I_pe = ((ei/e)*exp((ec-e))/((1+r)))^exp(ec-e); 


% invariants of T_hat for the ratio a_1 of Yao et al. (2015)
I1 = T_str(1) + T_str(2) + T_str(3);
% I2 = T1 T2 + T2 T3 + T3 T1 = (I1^2 - tr(T^2))/2
I2 = 0.5*(I1^2 - T_str'*M*T_str);
% I3 = det(T_hat), with the shear components (Voigt order 11, 22, 33, 12, 23, 31)
I3 = T_str(1)*(T_str(2)*T_str(3) - T_str(5)^2) ...
   - T_str(4)*(T_str(4)*T_str(3) - T_str(5)*T_str(6)) ...
   + T_str(6)*(T_str(4)*T_str(5) - T_str(2)*T_str(6));

% On the hydrostatic axis (q = 0) the formula of a_1 is 0/0 with limit a_1 = 1; a0 = 0 gives
% that limit and also covers sectors where the argument of the root is negative.
num_a1 = (I1*I2 - I3)*(I1^2 - 3*I2);
den_a1 = I1*I2 - 9*I3;
a0 = 0;  % hydrostatic limit (F = 1)
a0_fallback = 1;  % 1 = the guard set a0 = 0 (logging only)
if abs(den_a1) > 1e-14 && (num_a1/den_a1) > 0
    a12 = 3*sqrt(num_a1/den_a1);
    a13 = sqrt(I1^2 - 3*I2);  % q of the normalized stress
    if abs(a12 - a13) > 1e-14
        a1 = 2*I1/(a12 - a13);
        if a1 > 0
            a0 = log(a1);
            a0_fallback = 0;  % formula evaluated
        end
    end
end
% a0_fallback logs the guard away from the hydrostatic axis (logging only).
if a0_fallback == 1 && (I1^2 - 3*I2) <= 1e-12  % on the axis the guard is the exact limit
    a0_fallback = 0;  % not logged
end



% Generalized failure surface parameter Omega (Yao et al., 2015; Qian et al., 2023)
% Omega=0 -> Drucker-Prager (circular in pi-plane)
% Omega=1 -> Matsuoka-Nakai (curved triangle in pi-plane)
if numel(parms) >= 30
    Omega_param = parms(30);  % Omega = parms(30)
else
    Omega_param = 0;  % shorter parameter vectors
end
a01= real(1/exp(a0*Omega_param));







% r = K_i/G_i is a material constant (Qian et al. 2023); F(Omega) enters only a_g.
r_parms = parms(18);  % K_i/G_i


exp1 = nparam*e*(3*p/hs)^nparam;

% a_g = a_g(phi_c) exp(a0 Omega) = a_g(phi_c)/F, so that the failure locus is M = M_c F
% (Yao et al. 2015); with Omega = 0, F = 1.
ag = sqrt(3)/2*(3-sin(phic))/(sqrt(2)*sin(phic))*exp(a0*Omega_param);  % a_g(phi_c)/F
f_a= 1+1/3*ag^2-sqrt(3)/3*ag; %Herle and Kolymbas, 2004
f_v= 3/2*r_parms - f_a;
fd   = (e/ec)^(alpha);

fs = 2*(1+e)/(3*1.0*r_parms)*(1/exp1);
% tensors L and N
Lep = I_pe*fs*(I*(3*p) - f_v*T*kron_delta + ag^2*(T*T')/(3*p));  % L = 3p I_pe f_s (I4 + f_v T_hat (x) I + a_g^2 T_hat (x) T_hat), 3p = -tr(T)
Nep = -I_pe*fs*fd*(ag*(T + T_star));  % N = 3p I_pe f_s f_d a_g (T_hat + T_hat*); sig_dot = L : D + N ||D||


global log_internal_vars log_index
log_internal_vars.fs(log_index) = fs;
log_internal_vars.I_pe(log_index) = I_pe;
log_internal_vars.f_v(log_index) = f_v;
log_internal_vars.a01(log_index) = a01;
log_internal_vars.a0(log_index) = a0;
log_internal_vars.a0_fallback(log_index) = a0_fallback;
log_internal_vars.ag(log_index) = ag;

%% fabric and semifluidized state
cz          = parms(20);
zmax        = parms(21);
cl          = parms(22);
nl          = parms(23);
pth         = parms(24);
cr          = parms(25);
lambda1     = parms(26);
lambda2     = parms(27);

Mc = 6*sin(phic)/(3-sin(phic));
% F_d = q/(p M_c f_d F) - 1; the fabric evolves only where F_d > 0 (Liao et al. 2022).
FD_SIN_A01 = false;  % false: F_d includes F (the first branch is not used)
if FD_SIN_A01
    Fd = (qdev/p)/(Mc*fd)-1;  % not used
else
    Fd = (qdev/p)/(Mc*fd*a01)-1;  % F_d of the manuscript
end


% evolution of the fabric z (Liao et al. 2022)
if sqrt(deps'*I*deps)  ~=  0
        dev_strain_rate_norm = sqrt(de'*I*de);
% without a deviatoric component the direction of the fabric is set to zero
        if dev_strain_rate_norm > 0
            dev_strain_rate = de/dev_strain_rate_norm;
        else
            dev_strain_rate = zeros(6,1);
        end
        norm_deps = sqrt(deps'*I*deps);        
    if Fd > 0  % z evolves only after phase transformation (F_d > 0)
        z_dot = cz*Fd*norm_deps*(zmax*dev_strain_rate - zint);
    else
        z_dot = zeros(6,1);
    end
        
else
    dev_strain_rate_norm = 0;
    dev_strain_rate = zeros(6,1);
    z_dot = zeros(6,1);
end


%% auxiliary variable y(29) and FF (not used by the published model)
if zint'*deps > 0 && sqrt(zint'*zint) >= Zdd
    dZZ = sqrt(z_dot'*z_dot);
else
    dZZ = 0;
end

FF = (1 - Zdd/zmax);
%% factor A_d = 1 + <-z : n> of the fabric (Liao et al. 2022)
% GFL_CMN = 0: the branch with a Lode-dependent factor is not used.
GFL_CMN = 0;  % 0 in the published model
if zint'*I*dev_strain_rate >= 0
    Ad = 1;
elseif GFL_CMN > 0
    gMN  = real(exp(-a0));  % M(theta)/M_c (1 in triaxial compression)
    gE   = (3 - sin(phic))/(3 + sin(phic));  % M_e/M_c
    c_fl = GFL_CMN*gE;  % c_fl
    g_fl = 1 - (1 - gMN)/(1 - gE)*(1 - c_fl);  % 1 in compression, c_fl in extension
    g_fl = min(max(g_fl, min(c_fl, 1)), 1);  % bounded to [c_fl, 1]
    Ad   = 1 + (-zint'*I*dev_strain_rate)/g_fl;  % Tafili et al. (2024), Eq. 14
else
    Ad = 1 + -zint'*I*dev_strain_rate;  % Liao et al. (2022)
end


B  = Lep\Nep;
Bp = 1/3*kron_delta'*stress_trace(B); % I*tr(B)/3
Bs = B-Bp;
% Optional taper h_pt of the volumetric flow, parms(37) = c_h and parms(38) = h_0, with the
% variant parms(42) = tent. Not part of the published model: c_h = 0 gives h_pt = 1.
if numel(parms) >= 37, c37_r3 = parms(37); else, c37_r3 = 0; end
if numel(parms) >= 38, h0_r3  = parms(38); else, h0_r3  = 0; end
if numel(parms) >= 42, tent_r41 = parms(42); else, tent_r41 = 0; end
if c37_r3 ~= 0
    if tent_r41 >= 1 && (tent_r41 == 1 || p < pth)
        h_pt = h0_r3 + (1 - h0_r3)*min(abs(Fd), 1)^c37_r3;  % variant tent
    else
        h_pt = h0_r3 + (1 - h0_r3)*max(-Fd, 0)^c37_r3;  % taper
    end
else
    h_pt = 1;
end
Bnew = Ad*h_pt*Bp + Bs;

% N^new = L : B^new on isochoric increments, |tr(deps)| <= 1e-8 ||deps|| (relative tolerance:
% under mixed control deps comes from the Newton iteration).
tol_Dv_gate = 1e-8;
if abs(Dv) <= tol_Dv_gate*sqrt(deps'*I*deps)
Nep  =  Lep*Bnew;  % N^new = L : B^new (Liao et al. 2022)
end


% semifluidized state (Barrero et al. 2020; Liao et al. 2022)
pr = p/(pth);
fl = 0.01;  % f_l (Barrero et al. 2020; Liao et al. 2022)
if numel(parms) >= 43 && parms(43) > 0  % optional f_l = parms(43), absent in the parameter files
    fl = parms(43);
end

% S_e = p_r^(lambda l) + f_l for p_r <= 1 and S_e = 1 for p_r > 1; p_r >= 0 because inv_s
% bounds p from below.
if pr <= 1
    % Optional factor (p_in/p_inr)^a of Barrero et al. (2020), Eq. 5, on the generation of l,
    % parms(31:33). Not part of the published model: the parameter files set a = 0.
    if parms(31) ~= 0
        if numel(parms) < 33 || parms(32) <= 0 || parms(33) <= 0
            error('hyp_stif:A22_sin_pin', ...
                'a = %g is active but p_inr and p_in are not set.', parms(31));
        end
        fpin_a22 = (parms(33)/parms(32))^parms(31);
        l_gen = fpin_a22*abs(des)*( cl*(1-pr )*(1-lint)^nl );  % generation of l
    else
    l_gen   = abs(des)*( cl*(1-pr )*(1-lint)^nl );  % generation of l
    end
l_dot2  = 0*abs(Nep'*deps)*( 0.3*cl*(1-pr )*(1-lint2)^nl ) - cr*lint*abs(dev);
    
    
lambda= lambda1*exp(lambda2*((ei-e)/(ei-ed)));

    bbb = 1;

    Se    = (1 - (1-pr))^(lambda*bbb*lint) + fl;

else
    
    l_gen = 0;
    l_dot2= 0;
    Se    = 1;

end
% return of l to zero, outside <1 - p_r> (Barrero et al. 2020, Eq. 5; Liao et al. 2022, Eq. 10)
l_dot = l_gen - cr*lint*abs(dev);

if Dv > 0
    Dv = Dv;
else
    Dv = 0;
end

dE= Dv*p/(3*p)+qdev*Ds/(3*p);  % auxiliary rate of y(27) (not used by the model)
d_strain2 = dev_strain_rate_norm;

Hep = zeros(6,1);
Hep(1:3) = (1+e);  % de/dt = (1 + e) tr(D), negative in contraction




log_internal_vars.eps_a(log_index) = y(3); 
log_internal_vars.FF(log_index) = FF;
log_internal_vars.dZZ(log_index) = dZZ;
log_internal_vars.qdev(log_index) = qdev;
log_internal_vars.p(log_index) = p;
log_internal_vars.pr(log_index) = pr;
log_internal_vars.Fd(log_index) = Fd;
log_internal_vars.dev_strain_rate_norm(log_index) = dev_strain_rate_norm;
% logging only: A_d and ||z||
log_internal_vars.Ad(log_index) = Ad;
log_internal_vars.z_norm(log_index) = sqrt(zint'*zint);
log_index = log_index + 1;
