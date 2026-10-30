function y = espejo_estado(y)
% ESPEJO_ESTADO  Exact map between the convention of the model (compression negative, as in
%   von Wolffersdorff 1996, Niemunis & Herle 1997 and Liao et al. 2022) and the laboratory
%   convention (compression positive: data, drivers and plots). It is an involution: the same
%   call maps in both directions.
%
%   State y (31 x 1, or 31 x N by columns):
%     change sign:  1:6 eps, 7:12 sig, 14:19 delta (intergranular strain), 20:25 z (fabric)
%     unchanged:    13 e, 26 l, 28 eps_cyc, 30 eps_mon and the auxiliary slots 27, 29, 31
%   0 - y is used instead of -y so that zero slots stay +0, never -0; for any nonzero number
%   both forms give the same exact negation (IEEE 754).
IMPAR = [1:12, 14:25];
y(IMPAR, :) = 0 - y(IMPAR, :);
end
