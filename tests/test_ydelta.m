function ok = test_ydelta()
%TEST_YDELTA  Tests of the detector y_delta of the cyclic memory (model/M_istr.m).
%
%   ok = test_ydelta()
%
%   Checks, on synthetic states and without integrating, the six requirements fixed for the
%   form of y_delta before it was adopted (README.md, "Cyclic memory and the detector y_delta"):
%     T1  0 <= y_delta <= 1
%     T2  independent of the size of the strain increment
%     T3  independent of the stress level (operators scaled as p = 50, 100, 400, 800 kPa)
%     T4  exactly zero at a reversal (strain increment against delta_hat)
%     T5  keeps eps_cyc in [0, 1]: rate >= 0 at eps_cyc = 0 and <= 0 at eps_cyc = 1
%     T6  continuous as ||d(eps)|| -> 0: zero for a zero increment, no NaN
%   on 1000 random states with each parameter set (parms(36) = 1). A negative control runs the
%   previous form of the detector (parms(36) = 0), which must fail T1, T2 and T3: the tests
%   discriminate. Prints one line per check and RESULT: PASS or FAIL; returns true on PASS.
%
%   Runs in MATLAB R2020a or later and in GNU Octave.

root = fileparts(fileparts(mfilename('fullpath')));
addpath(fullfile(root, 'model'), fullfile(root, 'params'));
for fn = {'M_istr', 'params_KFS', 'params_BBS'}
    assert(strncmpi(which(fn{1}), root, numel(root)), ...
           'test_ydelta: %s.m is taken from %s (current folder or earlier on the path).', fn{1}, which(fn{1}));
end
global log_internal_vars log_index %#ok<GVMIS>
saved = {log_internal_vars, log_index};
cleanup = onCleanup(@() restore_log(saved)); %#ok<NASGU>
log_internal_vars = struct();   log_index = 1;
rng(42);
NS = 1000;   NC = 200;   M2 = diag([1 1 1 0.5 0.5 0.5]);
names = {'T1 bounded in [0,1]', 'T2 step size', 'T3 stress level', 'T4 zero at a reversal', ...
         'T5 eps_cyc stays in [0,1]', 'T6 continuity at zero rate'};
ok = true;
for sand = {'KFS', 'BBS'}
    parms = feval(['params_' sand{1}], 'cyclic');
    assert(parms(36) == 1, 'test_ydelta: parms(36) must be 1 in params_%s.', sand{1});
    nf = zeros(1, 6);   worst = zeros(1, 6);
    for k = 1:NS
        [L, N, d, de, ec, em] = random_state(parms, M2);
        y = ydelta(parms, L, N, de, d, ec, em);
        nf(1) = nf(1) + ~(y >= 0 && y <= 1);
        y2 = [ydelta(parms, L, N, de/2, d, ec, em), ydelta(parms, L, N, 2*de, d, ec, em), ...
              ydelta(parms, L, N, 1e-3*de, d, ec, em)];
        e2 = max(abs(y2 - y));   worst(2) = max(worst(2), e2);   nf(2) = nf(2) + (e2 > 1e-13);
        s = [0.5 1 4 8];   y3 = zeros(1, 4);
        for j = 1:4, y3(j) = ydelta(parms, s(j)*L, s(j)*N, de, d, ec, em); end
        e3 = max(abs(y3 - y));   worst(3) = max(worst(3), e3);   nf(3) = nf(3) + (e3 > 0);
        c = d'*M2*de;
        if c ~= 0, nf(4) = nf(4) + (ydelta(parms, L, N, -sign(c)*de, d, ec, em) ~= 0); end
        [~, r0] = ydelta(parms, L, N, de, d, 0, em);   [~, r1] = ydelta(parms, L, N, de, d, 1, em);
        nf(5) = nf(5) + (r0 < 0 || r1 > 0);
        y6 = [ydelta(parms, L, N, zeros(6, 1), d, ec, em), ydelta(parms, L, N, 1e-30*de/norm(de), d, ec, em)];
        worst(6) = max(worst(6), max(abs(y6)));
        nf(6) = nf(6) + (any(isnan(y6)) || y6(1) ~= 0 || abs(y6(2)) > 1e-12);
    end
    fprintf('\n%s, parms(36) = 1, %d random states\n', sand{1}, NS);
    lab = {'', 'largest change', 'largest change', '', '', 'largest |y_delta|'};
    for t = 1:6
        if isempty(lab{t}), fprintf('  %-27s %4d failures\n', names{t}, nf(t));
        else, fprintf('  %-27s %4d failures   %s %.1e\n', names{t}, nf(t), lab{t}, worst(t)); end
    end
    ok = ok && all(nf == 0);
    p0 = parms;   p0(36) = 0;   nc = zeros(1, 3);
    for k = 1:NC
        [L, N, d, de, ec, em] = random_state(p0, M2);
        y = ydelta(p0, L, N, de, d, ec, em);
        nc(1) = nc(1) + ~(y >= 0 && y <= 1);
        nc(2) = nc(2) + (abs(ydelta(p0, L, N, 2*de, d, ec, em) - y) > 1e-13*max(1, abs(y)));
        nc(3) = nc(3) + (ydelta(p0, 8*L, 8*N, de, d, ec, em) ~= y);
    end
    fprintf('  negative control, parms(36) = 0: T1 %d, T2 %d, T3 %d failures of %d (must be > 0)\n', nc, NC);
    ok = ok && all(nc > 0);
end
if ok, fprintf('\nRESULT: PASS\n'), else, fprintf(2, '\nRESULT: FAIL\n'); end
end

function [y, rate] = ydelta(parms, L, N, de, d, ec, em)
% y_delta and d(eps_cyc)/dt from model/M_istr.m; the detector is read from its log.
global log_internal_vars log_index %#ok<GVMIS>
[~, ~, rate] = M_istr(L, N, de, d, parms, ec, 1, em);
y = log_internal_vars.yh(log_index);
end

function [L, N, d, de, ec, em] = random_state(parms, M2)
% Stiffness-like L and N, intergranular strain with ||delta|| in (0, 1.5 R] (rho = ||delta||/R
% below 1 and at the cap), strain increments over four decades, memories in [0, 1].
A = randn(6);   L = (A*A' + 6*eye(6))*1e3;   N = randn(6, 1)*1e2;
d = randn(6, 1);   d = d/sqrt(d'*M2*d)*parms(14)*1.5*rand;
de = randn(6, 1)*10^(-8 + 4*rand);
ec = rand;   em = rand;
end

function restore_log(saved)
global log_internal_vars log_index %#ok<GVMIS>
log_internal_vars = saved{1};   log_index = saved{2};
end
