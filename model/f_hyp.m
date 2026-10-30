function F = f_hyp(y,S,E,V,parms)

% F_HYP: right-hand side of the evolution equations of the state y under the mixed control
%

M=[1,  0,  0,  0,  0,  0
   0,  1,  0,  0,  0,  0
   0,  0,  1,  0,  0,  0
   0,  0,  0,  2,  0,  0
   0,  0,  0,  0,  2,  0
   0,  0,  0,  0,  0,  2];

M2=[1,  0,  0,  0,    0,    0
   0,  1,  0,  0,    0,    0
   0,  0,  1,  0,    0,    0 
   0,  0,  0,  0.5,  0,    0
   0,  0,  0,  0,    0.5,  0
   0,  0,  0,  0,    0,    0.5];
kron_delta = [1;1;1;0;0;0];

mR	   	= parms(12);
ny 		= max(size(y));
qint 		= y(13:ny,1);
istrain		= qint(2:7,1);

ny = max(size(y));
F = zeros(ny,1);

[Lep] = hyp_stif(y,parms,[0,0,0,0,0,0]');
Hdel = zeros(6,6);

Maux=Lep*mR;
A    = S*Maux+E;
depsaux = A\V;

[Lep,Nep,Hep,Ftensor_dot,H, Se, dE,p,FF,dZZ,~,ldot2] = hyp_stif(y,parms,depsaux);

% Optional state dependence of chi_max, parms(40) = k_chi and parms(41) = psi_ref. Not part of
% the published model: both parameter files set k_chi = 0.
parms_mi = parms;
if numel(parms) >= 40 && parms(40) ~= 0
    psi_r3b = y(13,1) - parms(8)*exp(-(3*p/parms(5))^parms(6));
    if numel(parms) >= 41, psiref_r3b = parms(41); else, psiref_r3b = -0.181; end
    parms_mi(29) = parms(29)*exp(parms(40)*(psi_r3b - psiref_r3b));
end


%% compute A matrix and solve for deps

Maux=Lep*mR;
A    = S*Maux+E;
depsaux = A\V;

[Mep,Hdel,dStrain,dStrain2]=M_istr(Lep,Nep,depsaux,istrain,parms_mi,y(28,1),FF,y(30,1));
Mep = Mep*(1/3*(1-Se)*(kron_delta.*kron_delta') + Se*eye(6));  % M^new = M [(1 - S_e)/3 I (x) I + S_e I4] (semifluidized state)


A    = S*Mep+E;
depsMNR = A\V;
depsinit = depsMNR;
sigpresc = Mep*depsMNR;

[Mep,Hdel,dStrain,dStrain2]=M_istr(Lep,Nep,depsMNR,istrain,parms_mi,y(28,1),FF,y(30,1));
Mep = Mep*(1/3*(1-Se)*(kron_delta.*kron_delta') + Se*eye(6));  % M^new = M [(1 - S_e)/3 I (x) I + S_e I4] (semifluidized state)

%% Modified Newton-Raphson interations for correction of deps
stresscontrol=zeros(6,1);
for i = 1:6
  for j = 1:6
    if  (S(i,j) > 0)
      stresscontrol(j)=1;
    end
  end
end

isstresscont=sqrt(stresscontrol'*M*stresscontrol);

if isstresscont > 0
  tol_mnriter  = parms(3);
  itererror=1000;
  max_iter = 50;
  iter = 0;
  
  while (itererror > tol_mnriter) && (iter < max_iter)
        iter = iter + 1;
        sigest= Mep*depsMNR;
        unbalsig=sigpresc-sigest;
 
        for i = 1:6
	  if  (stresscontrol(i) == 0)
	    depsMNR(i)=depsinit(i);
	    unbalsig(i)=0;
	  end
        end

        depsMNR=depsMNR + Mep\unbalsig;
        itererror=sqrt(unbalsig'*M*unbalsig);

        [Mep,Hdel,dStrain,dStrain2]=M_istr(Lep,Nep,depsMNR,istrain,parms_mi,y(28,1),FF,y(30,1));
        Mep = Mep*(1/3*(1-Se)*(kron_delta.*kron_delta') + Se*eye(6));  % M^new = M [(1 - S_e)/3 I (x) I + S_e I4] (semifluidized state)

  end
  if iter >= max_iter
        warning('Modified Newton-Raphson reached maximum iterations (%d) with error %e', max_iter, itererror);
  end
end
%% F vector

F(1:6,1)   = depsMNR;
F(7:12,1)  = Mep*depsMNR;
de= Hep'*depsMNR;
distrain=Hdel'*depsMNR;
F(13,1) = de;
F(14:19,1) = distrain;
F(20:25,1) = Ftensor_dot;
F(26,1) = H;
F(27,1) = dE;
F(28,1) = dStrain;
F(29,1) = dZZ;
F(30,1) = dStrain2;
% slot 31 is not used
F(31,1) = 0;



