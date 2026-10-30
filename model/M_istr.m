 function [Mep,Hdel,d_strain,d_strain2] = M_istr(Lep,Nep,deps,istrain,parms,Strain_total,FF,Strain_total2)

% computes matrix M of the intergranular strain concept by Niemunis and Herle (1997)
% Compression negative (von Wolffersdorff 1996; Niemunis & Herle 1997). In the loading branch
% the stiffness includes +rho^chi N (x) delta_hat (Niemunis & Herle 1997, Eq. 8).

M2=[1,  0,  0,  0,    0,    0
   0,  1,  0,  0,    0,    0
   0,  0,  1,  0,    0,    0 
   0,  0,  0,  0.5,  0,    0
   0,  0,  0,  0,    0.5,  0
   0,  0,  0,  0,    0,    0.5];

I=[1,  0,  0,  0,  0,  0
   0,  1,  0,  0,  0,  0
   0,  0,  1,  0,  0,  0
   0,  0,  0,  1,  0,  0
   0,  0,  0,  0,  1,  0
   0,  0,  0,  0,  0,  1];

mR= parms(12);
mT= parms(13);
Rparam= parms(14) ;
betar= parms(15);
chimax=parms(29);  % chi_max

% chi grows with the cyclic memory eps_cyc (Poblete et al. 2016)
chi    = (parms(16) + (Strain_total *(chimax - parms(16))));


istrain_norm=sqrt(istrain'*M2*istrain);
TINY=1.e-20;
istrain_dir=zeros(6,1);

if  (istrain_norm>TINY)
     istrain_dir=istrain/istrain_norm;
end

istraindir_D=istrain_dir'*M2*deps;
rho=istrain_norm/Rparam;

if rho > 1
    rho = 1;
end

LijmnSmn=Lep*istrain_dir;
LijmnSmnSkl=LijmnSmn*istrain_dir'*M2;  % contraction delta_hat : deps with the metric M2
NijSkl=Nep*istrain_dir'*M2;  % dyadic product N (x) delta_hat, contracted with M2

Mep=(mT*rho^chi+mR*(1-rho^chi))*Lep;

% Optional floor g = parms(39) of the factor of N in the loading branch. Not part of the
% published model: both parameter files set g = 0.
if numel(parms) >= 39, g39_r3 = parms(39); else, g39_r3 = 0; end
rcN_r3 = max(rho^chi, g39_r3);
if(istraindir_D>0)
  Mep=Mep+(1-mT)*rho^chi*LijmnSmnSkl+rcN_r3*NijSkl;  % loading (Niemunis & Herle 1997, Eq. 8)
  Hdel=I-rho^betar*M2*istrain_dir*istrain_dir';
else
  Mep=Mep+(mR-mT)*rho^chi*LijmnSmnSkl;
  Hdel=I;
end



dev_strain_rate_norm = sqrt(deps'*M2*deps);  % norm of the strain increment (Voigt, engineering shear: metric M2)
% Detector y_delta of the cyclic memory, selected by parms(36):
%   1 -> y_delta = rho^chi <delta_hat : deps> / ||deps||, the form of the manuscript, adapted
%        from y_h of Poblete et al. (2016) and Fuentes et al. (2020): a cosine in [0,1],
%        independent of the stress level and of the step, and zero at a reversal;
%   0 -> the previous form, a projection on rho^chi N, kept as the negative control of the tests.
% Both parameter files set parms(36) = 1. For ||deps|| <= TINY the second expression is used,
% and its value is then negligible. Development and tests: README.md, tests/test_ydelta.m.
if numel(parms) >= 36, yh_mode = parms(36); else, yh_mode = 0; end
norm_deps_M2 = sqrt(deps'*M2*deps);
if yh_mode == 1 && norm_deps_M2 > TINY
    yh = rho^chi * max(istraindir_D, 0) / norm_deps_M2;  % y_delta of the manuscript
else
    yh = -(rho^chi*Nep)'*deps;  % previous form
end

% Rates of the two memories: parms(34) = eta for eps_cyc = y(28) and parms(35) = kappa for
% eps_mon = y(30). Earlier versions named these slots kappa_rate and eta_rate (inverted).
if numel(parms) >= 34
    eta_rate_cyc = parms(34);  % eta
else
    eta_rate_cyc = 20;
end

if numel(parms) >= 35
    kappa_rate_mon = parms(35);  % kappa
else
    kappa_rate_mon = 15;
end

d_strain = eta_rate_cyc*(1 - yh - Strain_total) *dev_strain_rate_norm;  % d(eps_cyc)/dt = eta (1 - y_delta - eps_cyc) ||d(eps)/dt||
% d(eps_mon)/dt = kappa (1 - eps_mon) ||d(eps)/dt||. eps_mon drives the ramp of the mobilized
% friction angle in hyp_stif.m, so kappa also acts under cyclic loading.
d_strain2 = kappa_rate_mon *(1 - Strain_total2)*dev_strain_rate_norm;





global log_internal_vars log_index
log_internal_vars.d_strain(log_index) = d_strain;
log_internal_vars.Strain_total(log_index) = Strain_total;
log_internal_vars.Strain_total2(log_index) = Strain_total2;
log_internal_vars.d_strain2(log_index) = d_strain2;
log_internal_vars.chi(log_index) = chi;
log_internal_vars.yh(log_index) = yh;
log_internal_vars.rho(log_index) = rho;  % rho used in y_delta (capped at 1)
log_internal_vars.rho_raw(log_index) = istrain_norm/Rparam;  % rho before the cap (logging only)
log_internal_vars.yh_mode(log_index) = yh_mode;  % form of the detector (logging only)

end
