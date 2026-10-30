function [SS,EE,INV_S,INV_E,HARD] = updateModel_stress(y0,parms,nspb,path_info,sig_input,sig_input2)

% UPDATE: compute the evolution of strain, stress and internal variables
%         over the prescribed loading path
%
% version 1.0 for rate-independent elastoplastic models
%
% integration methods implemented:
% explicit adaptive Runge-Kutta (3rd order) with error control 
%
% written by C. Tamagnini - jan. 2012

%% initialize load rate vector

V=zeros(6,1);

%% recover input data
code = [];
tol_f=parms(1);

ny = max(size(y0));

eps  = y0(1:6,1);
sig  = y0(7:12,1);
qint = y0(13:ny,1);

icode = path_info(1,:);
nstep = path_info(2,:);
DX    = path_info(3,:);


dx = DX./nstep;  % increment size for each sp branch

%% copy initial state into global output arrays

kstep = 1;

[p,q,z] = inv_s(0 - sig);  % invariants of the stress and strain of the model (compression negative)
[epsv,epss] = inv_e(0 - eps);

SS(kstep,:)=sig';
EE(kstep,:)=eps';
INV_S(kstep,:)=[p,q,z];
INV_E(kstep,:)=[epsv,epss];
HARD(kstep,:)=[qint'];

%% loop over the SPB

for i=1:nspb
    if -(-1)^i>0
    sig_obj = -sig_input*(-1)^i;
    else
    sig_obj = -sig_input2*(-1)^i;   
    end

	n=100000; kstep0 = kstep;  % n: maximum number of steps per branch; kstep0: first step of the branch
	k=icode(i);
    dload = dx(i);

% loop over load steps

	while abs(sig(3) - sig(1)-sig_obj) > 1e-3 && (kstep - kstep0) < n

		kstep=kstep+1;
 
% load vector V
        txx = min(max(abs(sig(3) - sig(1)-sig_obj) , 1),5);
        V(6)=txx*dload;



% initial state

    y_k=[eps',sig',qint']';
%  hypoplastic evolution equation

% The core integrates in the convention of the model (compression negative); y_k, V, SS, EE
% and HARD stay in the laboratory convention (compression positive). espejo_estado is an exact
% involution, and so is 0 - V. The branch stops if the substepping fails (code = 1).
        [y_k , code] = hypo_update(espejo_estado(y_k),0 - V,parms,k);
        y_k = espejo_estado(y_k);
    
        if code == 1
            return
        end
% recover state variables and invariants at the end of substepping

		eps  = y_k(1:6,1);
		sig  = y_k(7:12,1);
		qint = y_k(13:ny,1);

        [p,q,z] = inv_s(0 - sig);  % invariants of the stress and strain of the model (compression negative)
        [epsv,epss] = inv_e(0 - eps);
        
% move final states into stress and strain path vectors

        SS(kstep,:)=sig';
        EE(kstep,:)=eps';
        INV_S(kstep,:)=[p,q,z];
        INV_E(kstep,:)=[epsv,epss];
        HARD(kstep,:)=[qint'];

        
        
% triaxial branch: stop when q = sig(3) - sig(1) reaches the target sig_obj

        if -(-1)^i > 0
          if sig_obj < sig(3) - sig(1)
              sig(3) - sig(1) - sig_obj;
              break
          end
        else
            
            if sig_obj > sig(3) - sig(1)
                sig_obj - (sig(3) - sig(1));
                break
            end
        end
                
% bottom of the loop over load steps

	end

% bottom of the loop over stress path branches
 
end
