%% =====================================================================
%  Precise re-evaluation of the profile likelihoods and of the maximum
%  likelihood estimate (revision, Phase 1)
%  Run by typing  dengue_reestimate  in the Command Window, in the folder
%  that holds the output files of steps 1-4 of the README.
%
%  Why: in the submitted version the profile points (Figure 3) were each
%  evaluated with 4 particle filters of 2000 particles and plotted relative
%  to the maximum of their smooth, whereas the estimate of Table 3 was
%  evaluated with 20 filters of 10,000 particles. Some profile points then
%  lie above zero, the smooth profiles peak away from the estimate (pi near
%  0.76, v near 0.25, theta_X near 0.2), and the estimates of pi and v sit
%  on the edge of their intervals. Here every plotted profile point (the
%  best fit at each grid value) is re-evaluated with the same precision as
%  the estimate, so that profiles and estimate are on one scale.
%
%  Steps
%   1. Re-evaluate every profile point with 20 filters x 10,000 particles.
%      Resumable: results are appended to profile_precise.csv, and points
%      already there are skipped if the program is restarted.
%   2. Select the best candidates and evaluate them again, independently,
%      so that the choice of the maximum is not biased by selection.
%   3. Refine the best three by iterated filtering and evaluate the results.
%   4. New estimate; profile intervals from the precise points; Table 3.
%   5. Check of the likelihood at the estimate with a half-day step.
%  Output: profile_precise.csv, final_estimates_v2.csv (same columns as
%          final_estimates.csv), table3_v2.csv, Fig_profiles_v2.pdf
%
%  Time: about 4 s per particle filter of 10,000 particles (README), so
%  about 80 s per point; 60-80 profile points take 1.5-2 h, and steps 2-5
%  about 1 h more. With the Parallel Computing Toolbox the points run in
%  parallel.
%
%  Afterwards: if the estimate changed, copy final_estimates.csv to
%  final_estimates_v1.csv, then final_estimates_v2.csv to
%  final_estimates.csv, and rerun steps 5-12 of the README (figures,
%  thresholds, forecasts, sensitivity, control, checks).
%% =====================================================================
function dengue_reestimate(opts)
clc;  rng(2041);
if nargin < 1, opts = struct(); end
o = struct('n_rep', 20, 'Np', 10000, 'n_second', 5, 'n_refine', 3, ...
           'Np_if2', 2000, 'Nmif', 100, 'batch', 8, 'dt_check', true);
fn = fieldnames(opts);
for i = 1:numel(fn), o.(fn{i}) = opts.(fn{i}); end

[dat, covA] = load_fit_data();
F = fixed_parameters();
names = {'Khab','piD','amp','phase','sigX','thX','rC','kNB','lam0'};
sero.use = true;  sero.target = -log(1 - 0.21)/52;  sero.sd = log(2)/1.96;
pnames  = {'Khab', 'piD', 'v', 'thX'};
pattern = {'profile*_Khab_pen.csv', 'profile*_piD_pen.csv', 'profile*_v_pen.csv', 'profile*_thX_pen.csv'};
scale   = {'log', 'logit', 'log', 'log'};

%% ---- 0. the submitted estimate and its precisely evaluated competitors ----
E0 = read_estimates('final_estimates.csv', names);    % [9 x n], ll, se, lld, sed, foi
[~, i0] = max(E0.ll);
fprintf('Submitted estimate: penalised log-likelihood %.2f (se %.2f)\n', E0.ll(i0), E0.se(i0));
fprintf('   K %.3f  pi %.3f  v %.3f  thX %.3f\n', E0.nat(1,i0), E0.nat(2,i0), ...
        E0.nat(5,i0)/sqrt(2*E0.nat(6,i0)), E0.nat(6,i0));

%% ---- 1. profile points: the best fit at each grid value ---------------------
cand = [];  ptag = [];  pval = [];  lold = [];
for p = 1:4
    files = dir(pattern{p});
    V = [];  Lp = [];  Xp = [];
    for f = 1:numel(files)
        T = readtable(files(f).name);
        if ~ismember('loglik', T.Properties.VariableNames), continue; end
        Xf = zeros(9, height(T));
        for j = 1:9, Xf(j,:) = T.(names{j})'; end
        V = [V; round(T.value, 5)];  Lp = [Lp; T.loglik];  Xp = [Xp, Xf]; %#ok<AGROW>
    end
    if isempty(V)
        fprintf('No profile files found for %s (%s)\n', pnames{p}, pattern{p});  continue
    end
    ok = all(isfinite(Xp), 1)' & isfinite(Lp) & Xp(8,:)' > 1;
    V = V(ok);  Lp = Lp(ok);  Xp = Xp(:, ok);
    [u, ~, k] = unique(V);
    top = max(Lp);
    for i = 1:numel(u)
        idx = find(k == i);  [lm, m] = max(Lp(idx));
        if lm < top - 40, continue; end          % as in Figure 3
        cand = [cand, Xp(:, idx(m))]; %#ok<AGROW>
        ptag = [ptag, p];  pval = [pval, u(i)];  lold = [lold, lm]; %#ok<AGROW>
    end
    fprintf('Profile %-4s: %d grid values\n', pnames{p}, sum(ptag == p));
end
nc = size(cand, 2);

%% ---- 1b. precise evaluation, resumable ---------------------------------------
pfile = 'profile_precise.csv';
vn = [{'profile','value'}, names, {'loglik_old','loglik_pen','loglik_pen_se', ...
      'loglik_data','loglik_data_se','mean_foi'}];
if isfile(pfile)
    R = table2array(readtable(pfile));
else
    R = zeros(0, numel(vn));
end
todo = [];
for c = 1:nc
    % skip only if this exact fit was evaluated before: after another round
    % of dengue_profile2 the best fit at a grid value can change
    done = ~isempty(R) && any(R(:,1) == ptag(c) & abs(R(:,2) - pval(c)) < 1e-9 & ...
                              max(abs(R(:,3:11) - cand(:,c)') ./ max(abs(cand(:,c)'), 1e-12), [], 2) < 1e-8);
    if ~done, todo = [todo, c]; end %#ok<AGROW>
end
fprintf('%d profile points, %d still to evaluate (%d filters of %d particles each)\n', ...
        nc, numel(todo), o.n_rep, o.Np);
tic;
for b0 = 1:o.batch:numel(todo)
    bt = todo(b0:min(b0 + o.batch - 1, numel(todo)));
    res = zeros(numel(bt), 5);
    thb = to_trans(cand(:, bt));
    n_rep = o.n_rep;  Np = o.Np;
    parfor j = 1:numel(bt)
        [a, b, c2, d, e] = precise_eval(thb(:,j), n_rep, Np, dat, covA, F, sero);
        res(j,:) = [a, b, c2, d, e];
    end
    R = [R; ptag(bt)', pval(bt)', cand(:, bt)', lold(bt)', res]; %#ok<AGROW>
    writetable(array2table(R, 'VariableNames', vn), pfile);
    fprintf('  %d of %d evaluated (%.1f min)\n', min(b0 + o.batch - 1, numel(todo)), numel(todo), toc/60);
end

%% ---- 2. independent second evaluation of the best candidates -----------------
% pool: profile points (precise) and the earlier precisely evaluated fits
poolX  = [R(:, 3:11)', E0.nat];
poolL  = [R(:, 13)', E0.ll];
[~, ord] = sort(poolL, 'descend');
sel = [];
for i = ord                                     % distinct on the transformed scale
    th = to_trans(poolX(:, i));
    if isempty(sel) || min(vecnorm(to_trans(poolX(:, sel)) - th, 2, 1)) > 0.05
        sel = [sel, i]; %#ok<AGROW>
    end
    if numel(sel) == o.n_second, break; end
end
fprintf('\nSecond, independent evaluation of the best %d candidates\n', numel(sel));
S2 = zeros(numel(sel), 5);  th2 = to_trans(poolX(:, sel));
n_rep = o.n_rep;  Np = o.Np;
parfor j = 1:numel(sel)
    [a, b, c2, d, e] = precise_eval(th2(:,j), n_rep, Np, dat, covA, F, sero);
    S2(j,:) = [a, b, c2, d, e];
end
for j = 1:numel(sel)
    fprintf('  candidate %d: first %.2f, second %.2f (se %.2f) | K %.3f pi %.3f v %.3f thX %.3f\n', ...
            j, poolL(sel(j)), S2(j,1), S2(j,2), poolX(1,sel(j)), poolX(2,sel(j)), ...
            poolX(5,sel(j))/sqrt(2*poolX(6,sel(j))), poolX(6,sel(j)));
end

%% ---- 3. refinement by iterated filtering --------------------------------------
[~, o2] = sort(S2(:,1), 'descend');
nr = min(o.n_refine, numel(sel));
thr = zeros(9, nr);  S3 = zeros(nr, 5);
start = th2(:, o2(1:nr));  Np_if2 = o.Np_if2;  Nmif = o.Nmif;
fprintf('\nRefining the best %d by IF2 (%d iterations, %d particles)\n', nr, Nmif, Np_if2);
parfor j = 1:nr
    thj = if2(start(:,j), Np_if2, Nmif, dat, covA, F, 0.5, sero);
    [a, b, c2, d, e] = precise_eval(thj, n_rep, Np, dat, covA, F, sero);
    thr(:,j) = thj;  S3(j,:) = [a, b, c2, d, e];
end
for j = 1:nr
    fprintf('  refined %d: %.2f (se %.2f)\n', j, S3(j,1), S3(j,2));
end

%% ---- 4. the new estimate ------------------------------------------------------
X4 = [poolX(:, sel), from_trans(thr)];
S4 = [S2; S3];                                  % independent evaluations only
[~, best] = max(S4(:,1));
mle = X4(:, best);  llmax = S4(best, 1);
vmle = mle(5)/sqrt(2*mle(6));
fprintf('\nNew estimate: penalised log-likelihood %.2f (se %.2f), data %.2f\n', ...
        S4(best,1), S4(best,2), S4(best,3));
fprintf('   change from the submitted estimate: %+.2f log-likelihood units\n', llmax - E0.ll(i0));

% final_estimates_v2.csv: the independently evaluated candidates and the
% earlier precise fits, best first, in the columns of final_estimates.csv
Xall = [X4, E0.nat];
Sall = [S4; [E0.ll', E0.se', E0.lld', E0.sed', E0.foi']];
[~, ordr] = sort(Sall(:,1), 'descend');
Xall = Xall(:, ordr);  Sall = Sall(ordr, :);
T = array2table(Xall', 'VariableNames', names);
T.v = T.sigX ./ sqrt(2*T.thX);
T.loglik_pen = Sall(:,1);   T.loglik_pen_se = Sall(:,2);
T.loglik_data = Sall(:,3);  T.loglik_data_se = Sall(:,4);
T.mean_foi = Sall(:,5);     T.annual_risk = 1 - exp(-52*Sall(:,5));
writetable(T, 'final_estimates_v2.csv');

%% ---- 4b. profile intervals from the precise points ---------------------------
near = Xall(:, Sall(:,1) >= llmax - 1.92);     % precise fits within 1.92
nearv = near(5,:) ./ sqrt(2*near(6,:));
ci = zeros(4, 2);  est = [mle(1), mle(2), vmle, mle(6)];
fig = figure('Position', [100 100 900 700], 'Visible', 'off');
for p = 1:4
    Rp = R(R(:,1) == p, :);
    % one point per grid value: the precise evaluation of the current best fit
    if ~isempty(Rp)
        [~, ~, g] = unique(round(Rp(:,2), 9));
        keepg = false(size(Rp,1), 1);
        for gi = 1:max(g)
            ii = find(g == gi);  [~, m] = max(Rp(ii, 13));  keepg(ii(m)) = true;
        end
        Rp = Rp(keepg, :);
    end
    if isempty(Rp), ci(p,:) = nan;  continue; end
    x = Rp(:,2);  y = Rp(:,13);
    switch scale{p}
        case 'log',   tr = @log;  itr = @exp;
        case 'logit', tr = @(z) log(z./(1-z));  itr = @(z) 1./(1+exp(-z));
    end
    keep = y > llmax - 40;  x = x(keep);  y = y(keep);  yo = Rp(keep, 12);
    if numel(x) >= 5
        zg = linspace(min(tr(x)), max(tr(x)), 300);
        s  = loess_quadratic(tr(x), y, zg, 0.6);
    else                                        % too few points to smooth
        [zg, io] = sort(tr(x)');  s = y(io)';
    end
    top = max(max(s), llmax);
    inside = s >= top - 1.92;
    if p == 3, nv = nearv; else, nv = near(p + (p == 4)*2, :); end   % thX is row 6
    ci(p,:) = [min([itr(zg(inside)), nv]), max([itr(zg(inside)), nv])];
    subplot(2, 2, p);  hold on;
    patch([ci(p,1) ci(p,2) ci(p,2) ci(p,1)], [-35 -35 3 3], [0.78 0.86 0.94], ...
          'EdgeColor', 'none', 'FaceAlpha', 0.5);
    plot(x, yo - max(yo), 'o', 'Color', [0.7 0.7 0.7], 'MarkerSize', 4);
    plot(x, y - top, 'o', 'Color', [0.13 0.44 0.71], 'MarkerFaceColor', [0.13 0.44 0.71], 'MarkerSize', 4);
    plot(itr(zg), s - top, '-', 'Color', [0.13 0.44 0.71], 'LineWidth', 1.3);
    plot(est(p), llmax - top, 'p', 'Color', [0.84 0.38 0.20], 'MarkerFaceColor', [0.84 0.38 0.20], 'MarkerSize', 10);
    plot(xlim, [-1.92 -1.92], 'r--');
    ylim([-35 3]);  grid on;  box on;
    if ~strcmp(scale{p}, 'logit'), set(gca, 'XScale', 'log'); end
    ylabel({'Profile log-likelihood', '(relative to maximum)'});
    title(sprintf('(%s) %s', char('A' + p - 1), pnames{p}), 'HorizontalAlignment', 'left');
    if p == 1
        legend({'95% interval', 'first evaluation (4 x 2000)', 'precise (20 x 10,000)', ...
                'smooth', 'estimate'}, 'Location', 'south', 'Box', 'off', 'FontSize', 7);
    end
    [~, im] = max(s);
    if max(y) < llmax - 1
        fprintf(['Profile %-4s: WARNING - its best point is %.1f units below the estimate, so the\n' ...
                 '              profile maximisation has not converged; the interval below comes only\n' ...
                 '              from fits near the estimate. Run more rounds of dengue_profile2.\n'], ...
                pnames{p}, llmax - max(y));
    end
    fprintf('Profile %-4s: smooth peaks at %.3f; estimate %.3f; 95%% interval [%.3f, %.3f]%s\n', ...
            pnames{p}, itr(zg(im)), est(p), ci(p,1), ci(p,2), ...
            ternary(est(p) <= ci(p,1) + 1e-9 || est(p) >= ci(p,2) - 1e-9, '  <- estimate on the edge', ''));
end
save_pdf(fig, 'Fig_profiles_v2.pdf');

%% ---- 4c. Table 3 ----------------------------------------------------------------
p = F;  p.K = mle(1);  R0 = R0_fun(p);
pK = F;  pK.K = ci(1,1);  R0lo = R0_fun(pK);  pK.K = ci(1,2);  R0hi = R0_fun(pK);
rng_of = @(j) [min(near(j,:)), max(near(j,:))];
foi = S4(best, 5);  z = (log(foi) - log(sero.target)) / sero.sd;
fprintf('\nTable 3 (new):\n');
fprintf('  K      %.3f [%.3f, %.3f]\n', mle(1), ci(1,:));
fprintf('  pi     %.2f [%.2f, %.2f]\n', mle(2), ci(2,:));
fprintf('  v      %.2f [%.2f, %.2f]\n', vmle, ci(3,:));
fprintf('  thX    %.2f [%.2f, %.2f]\n', mle(6), ci(4,:));
lab = {'sigX', 5; 'amp', 3; 'phase', 4; 'rC', 7; 'kNB', 8; 'lam0', 9};
for j = 1:size(lab, 1)
    r = rng_of(lab{j,2});
    fprintf('  %-6s %.4g (range among fits within 1.92: %.4g-%.4g)\n', lab{j,1}, mle(lab{j,2}), r);
end
fprintf('  R0     %.2f [%.2f, %.2f]\n', R0, R0lo, R0hi);
fprintf('  annual infection risk of a seronegative %.0f%%\n', 100*(1 - exp(-52*foi)));
fprintf('  serological penalty at the estimate: %.2f (z = %.2f; the twofold edge is z = 1.96, penalty -1.92)\n', ...
        S4(best,1) - S4(best,3), z);
T3 = array2table([mle', vmle, R0, R0lo, R0hi, ci(:)', S4(best,:)], 'VariableNames', ...
    [names, {'v','R0','R0_lo','R0_hi','K_lo','pi_lo','v_lo','thX_lo','K_hi','pi_hi','v_hi','thX_hi', ...
     'loglik_pen','loglik_pen_se','loglik_data','loglik_data_se','mean_foi'}]);
writetable(T3, 'table3_v2.csv');

%% ---- 5. half-day step -----------------------------------------------------------
if o.dt_check
    l1 = zeros(1, o.n_rep);  l2 = zeros(1, o.n_rep);  thm = to_trans(mle);
    n_rep = o.n_rep;  Np = o.Np;
    parfor r = 1:n_rep
        l1(r) = pfilter_sub(thm, Np, dat, covA, F, sero, 1);
        l2(r) = pfilter_sub(thm, Np, dat, covA, F, sero, 2);
    end
    a = logmeanexp_se(l1);  b = logmeanexp_se(l2);
    fprintf('\nAt the estimate: penalised log-likelihood %.2f with a daily step, %.2f with a half-day step\n', a, b);
    fprintf('(a difference of a few units at fixed parameters is expected; Supplementary Section S4\n');
    fprintf(' shows that refitting absorbs it)\n');
end
fprintf('\nSaved profile_precise.csv, final_estimates_v2.csv, table3_v2.csv, Fig_profiles_v2.pdf\n');
end   % of main function

%% =====================================================================
%  Helpers of this program
%% =====================================================================
function E = read_estimates(fname, names)
    T = readtable(fname);
    E.nat = zeros(9, height(T));
    for j = 1:9, E.nat(j,:) = T.(names{j})'; end
    E.ll = T.loglik_pen';  E.se = T.loglik_pen_se';
    E.lld = T.loglik_data';  E.sed = T.loglik_data_se';  E.foi = T.mean_foi';
end

function [lp, sp, ld, sd, fo] = precise_eval(th, n_rep, Np, dat, cov, F, sero)
    % n_rep independent particle filters; log-mean-exp with jackknife se
    a = zeros(1, n_rep);  b = a;  f = a;
    for r = 1:n_rep
        [a(r), ~, b(r), f(r)] = pfilter(th, Np, dat, cov, F, sero);
    end
    [lp, sp] = logmeanexp_se(a);  [ld, sd] = logmeanexp_se(b);  fo = mean(f);
end

function out = ternary(c, a, b)
    if c, out = a; else, out = b; end
end

function ll = pfilter_sub(theta, Np, dat, cov, F, sero, nsub)
    % penalised log-likelihood with nsub integration steps per day
    P = repmat(from_trans(theta(:)), 1, Np);
    S = init_state(P, F);  N = numel(dat.y);  ll = 0;
    for n = 1:N
        [S, C] = advance_sub(S, P, dat.tstart(n), dat.ndays(n), F, nsub);
        rep = F.prep * (cov(n) > 0.5) .* P(7,:) + F.prep * (cov(n) <= 0.5);
        lw  = nb_logpmf(dat.y(n), rep.*C, P(8,:));
        if n == N, lw = lw + sero_penalty(S, dat, sero); end
        [w, inc] = normalise_weights(lw, Np);
        ll = ll + inc;
        S = S(:, systematic_resample(w));
    end
end

function [S, C] = advance_sub(S, P, t0, nd, F, nsub)
    % as advance, with nsub semi-implicit steps per day (dt = 1/(7 nsub))
    sn=S(1,:); sh=S(2,:); e=S(3,:); iha=S(4,:); ihs=S(5,:); h=S(6,:);
    r1=S(7,:); r2=S(8,:); ad=S(9,:); sd=S(10,:); ed=S(11,:); idd=S(12,:); X=S(13,:);
    L=S(14,:);
    dt = 1/(7*nsub); Ty = 365.25/7;
    mu = F.mu; p2 = F.g+mu; p3 = F.th+mu; p4 = F.psi+mu; p5 = F.vphi+mu; p7 = F.rho+mu;
    mut = F.muD; q = F.epsD + mut;
    Khab = P(1,:); piD = P(2,:);
    a1 = P(3,:).*cos(P(4,:));  b1 = P(3,:).*sin(P(4,:));
    corr = P(5,:).^2 ./ (4*P(6,:));
    ex   = exp(-P(6,:)*dt);
    sdX  = P(5,:) .* sqrt((1 - ex.^2) ./ (2*P(6,:)));
    C = zeros(size(sn));  t = t0;
    for k = 1:nd*nsub
        Z   = exp(X - corr);
        phi = F.phiD*(1 + a1*cos(2*pi*t/Ty) + b1*sin(2*pi*t/Ty)) .* Z;
        lH  = phi*F.bH .* idd;
        lD  = phi*F.bD .* (F.eta*iha + ihs);
        ndv = sd + ed + idd;
        Q   = F.th*iha + (1-F.sig)*F.psi*ihs + F.vphi*h;
        C   = C + F.N*(1-F.xi)*F.g*e*dt;
        L   = L + lH*dt;
        sn2  = (sn + mu*dt) ./ (1 + (lH + mu)*dt);
        sh2  = (sh + F.rho*r1*dt) ./ (1 + (F.chi*lH + mu)*dt);
        e2   = (e + lH.*(sn + F.chi*sh)*dt) / (1 + p2*dt);
        iha2 = (iha + F.xi*F.g*e*dt) / (1 + p3*dt);
        ihs2 = (ihs + (1-F.xi)*F.g*e*dt) / (1 + p4*dt);
        h2   = (h + F.sig*F.psi*ihs*dt) / (1 + p5*dt);
        r12  = (r1 + (1-piD).*Q*dt) / (1 + p7*dt);
        r22  = (r2 + piD.*Q*dt) / (1 + mu*dt);
        ad2  = (ad + F.tau*ndv*dt) ./ (1 + (F.alpha + F.muA*(1 + ad./Khab))*dt);
        sd2  = (sd + F.alpha*ad*dt) ./ (1 + (lD + mut)*dt);
        ed2  = (ed + lD.*sd*dt) / (1 + q*dt);
        id2  = (idd + F.epsD*ed*dt) / (1 + mut*dt);
        tot  = sn2 + sh2 + e2 + iha2 + ihs2 + h2 + r12 + r22;
        sn = sn2./tot; sh = sh2./tot; e = e2./tot; iha = iha2./tot;
        ihs = ihs2./tot; h = h2./tot; r1 = r12./tot; r2 = r22./tot;
        ad = ad2; sd = sd2; ed = ed2; idd = id2;
        X = X.*ex + sdX.*randn(size(X));
        t = t + dt;
    end
    S = [sn; sh; e; iha; ihs; h; r1; r2; ad; sd; ed; idd; X; L];
end
%% =====================================================================
%  Data, fixed parameters and estimates (as in the other programs)
%% =====================================================================
function [dat, covA] = load_fit_data()
    % monthly cases, January 2010 - December 2023 (the fitting period)
    D = readtable('thailand_monthly_dengue_2010_2025.csv');
    D.month_start = datetime(D.month_start);
    D = D(D.month_start <= datetime(2023,12,1), :);
    dat.y      = D.cases(:)';
    dat.ndays  = eomday(year(D.month_start), month(D.month_start))';
    dat.tstart = [0, cumsum(dat.ndays(1:end-1))] / 7;
    yr   = year(D.month_start)';
    covA = double(yr >= 2020 & yr <= 2022);
end

function F = fixed_parameters()
    F = struct('N',71160187,'mu',0.0002512,'g',1.1864,'xi',0.55,'th',1.0938, ...
        'psi',1.4,'sig',0.055,'vphi',1.638,'chi',0.62,'rho',0.0192,'eta',0.8, ...
        'phiD',2.87,'bH',0.375,'bD',0.375,'tau',21.12362,'alpha',0.56392, ...
        'muA',1.41218,'muD',0.21,'epsD',0.7,'prep',0.132);
end

function par = read_mle(fname)
    % first row (highest penalised log-likelihood) of an estimates file
    E = readtable(fname);
    [~, i] = max(E.loglik_pen);
    par = [E.Khab(i); E.piD(i); E.amp(i); E.phase(i); E.sigX(i); ...
           E.thX(i); E.rC(i); E.kNB(i); E.lam0(i)];
end
function s = loess_quadratic(x, y, xg, span)
    % local quadratic regression with tricube weights
    x = x(:);  y = y(:);  n = numel(x);  k = max(4, ceil(span*n));
    s = zeros(size(xg));
    for i = 1:numel(xg)
        d = abs(x - xg(i));  ds = sort(d);  h = ds(k) + 1e-12;
        w = (1 - (d/h).^3).^3;  w(d > h) = 0;
        X = [ones(n,1), x - xg(i), (x - xg(i)).^2];
        sw = sqrt(w);
        beta = (sw .* X) \ (sw .* y);
        s(i) = beta(1);
    end
end
function R0 = R0_fun(p)
    % basic reproduction number at the mean biting rate (equation for R0)
    mu = p.mu;  mut = p.muD;  q = p.epsD + mut;
    Rv = p.alpha*p.tau/((p.alpha + p.muA)*mut);
    m0 = p.alpha*p.K*(p.alpha + p.muA)/p.muA*(Rv - 1)/mut;
    p2 = p.g + mu;  p3 = p.th + mu;  p4 = p.psi + mu;
    R0 = p.phiD*sqrt(p.bH*p.bD*m0/mut * p.epsD/q * p.g/p2*(p.eta*p.xi/p3 + (1 - p.xi)/p4));
end
function u = levels(th, C)
    % 12 parameters -> control levels: rows (u1 Q1..Q4, u2 Q1..Q4, u3 Q1..Q4)
    u = repelem(C.umax, 4) ./ (1 + exp(-th(:)));
end

function [J, cases, ccost] = policy_cost(th, S0, par, H, F, C, seed)
    % total cost (burden + control) of the strategy for each simulated epidemic
    rng(seed);                                   % common random numbers
    u = levels(th, C);
    M = size(S0, 2);  P = repmat(par, 1, M);  S = S0;
    nm = numel(H.ndays);
    J = zeros(1, M);  cases = zeros(5, M);  ccost = 0;
    for n = 1:nm
        q = H.quarter(n);
        uk = [u(q); u(4 + q); u(8 + q)];
        [S, Cn, Ihs, Hh] = advance_ctrl(S, P, H.tstart(n), H.ndays(n), F, uk);
        wk = H.ndays(n) / 7;
        cc = 0.5 * sum(C.B .* uk.^2) * wk;
        J = J + C.A(1)*Ihs + C.A(2)*Hh + cc;
        ccost = ccost + cc;
        yrs = ceil(n / 12);
        cases(yrs, :) = cases(yrs, :) + F.prep * Cn;
    end
end

function c = cvar(J, a)
    % conditional value-at-risk: mean of the upper (1 - a) tail
    Js = sort(J(:));  k = ceil(a * numel(Js));
    c = mean(Js(k:end));
end

function save_pdf(fig, name)
    try
        exportgraphics(fig, name, 'ContentType', 'vector');
    catch
        set(fig, 'PaperPositionMode', 'auto');  print(fig, name, '-dpdf', '-bestfit');
    end
    close(fig);
end

function [S, C, Ihs, Hh] = advance_ctrl(S, P, t0, nd, F, u)
    % as advance, with controls u = [u1; u2; u3] constant over the month;
    % also returns the integrals of i_hs and h over the month (weeks)
    sn=S(1,:); sh=S(2,:); e=S(3,:); iha=S(4,:); ihs=S(5,:); h=S(6,:);
    r1=S(7,:); r2=S(8,:); ad=S(9,:); sd=S(10,:); ed=S(11,:); idd=S(12,:); X=S(13,:);
    L=S(14,:);
    dt = 1/7; Ty = 365.25/7;
    mu = F.mu; p2 = F.g+mu; p3 = F.th+mu; p4 = F.psi+mu; p5 = F.vphi+mu; p7 = F.rho+mu;
    mut = F.muD + u(3); q = F.epsD + mut;
    Khab = P(1,:); piD = P(2,:);
    a1 = P(3,:).*cos(P(4,:));  b1 = P(3,:).*sin(P(4,:));
    corr = P(5,:).^2 ./ (4*P(6,:));
    ex   = exp(-P(6,:)*dt);
    sdX  = P(5,:) .* sqrt((1 - ex.^2) ./ (2*P(6,:)));
    C = zeros(size(sn));  Ihs = zeros(size(sn));  Hh = zeros(size(sn));  t = t0;
    for k = 1:nd
        Z   = exp(X - corr);
        phi = (1 - u(1)) * F.phiD*(1 + a1*cos(2*pi*t/Ty) + b1*sin(2*pi*t/Ty)) .* Z;
        lH  = phi*F.bH .* idd;
        lD  = phi*F.bD .* (F.eta*iha + ihs);
        ndv = sd + ed + idd;
        Q   = F.th*iha + (1-F.sig)*F.psi*ihs + F.vphi*h;
        C   = C + F.N*(1-F.xi)*F.g*e*dt;
        Ihs = Ihs + ihs*dt;  Hh = Hh + h*dt;
        L   = L + lH*dt;
        sn2  = (sn + mu*dt) ./ (1 + (lH + mu)*dt);
        sh2  = (sh + F.rho*r1*dt) ./ (1 + (F.chi*lH + mu)*dt);
        e2   = (e + lH.*(sn + F.chi*sh)*dt) / (1 + p2*dt);
        iha2 = (iha + F.xi*F.g*e*dt) / (1 + p3*dt);
        ihs2 = (ihs + (1-F.xi)*F.g*e*dt) / (1 + p4*dt);
        h2   = (h + F.sig*F.psi*ihs*dt) / (1 + p5*dt);
        r12  = (r1 + (1-piD).*Q*dt) / (1 + p7*dt);
        r22  = (r2 + piD.*Q*dt) / (1 + mu*dt);
        ad2  = (ad + F.tau*ndv*dt) ./ (1 + (F.alpha + F.muA*(1 + (1 + u(2))*ad./Khab))*dt);
        sd2  = (sd + F.alpha*ad*dt) ./ (1 + (lD + mut)*dt);
        ed2  = (ed + lD.*sd*dt) / (1 + q*dt);
        id2  = (idd + F.epsD*ed*dt) / (1 + mut*dt);
        tot  = sn2 + sh2 + e2 + iha2 + ihs2 + h2 + r12 + r22;
        sn = sn2./tot; sh = sh2./tot; e = e2./tot; iha = iha2./tot;
        ihs = ihs2./tot; h = h2./tot; r1 = r12./tot; r2 = r22./tot;
        ad = ad2; sd = sd2; ed = ed2; idd = id2;
        X = X.*ex + sdX.*randn(size(X));
        t = t + dt;
    end
    S = [sn; sh; e; iha; ihs; h; r1; r2; ad; sd; ed; idd; X; L];
end

function S = filter_to_origin(theta, Np, dat, cov, F, sero)
    % particle filter through the fitting data; returns the filtered
    % particles at the origin (the serological penalty only reweights the
    % final step, as in the estimation)
    P = repmat(from_trans(theta(:)), 1, Np);
    S = init_state(P, F);
    N = numel(dat.y);
    for n = 1:N
        [S, C] = advance(S, P, dat.tstart(n), dat.ndays(n), F);
        rep = F.prep * (cov(n) > 0.5) .* P(7,:) + F.prep * (cov(n) <= 0.5);
        lw  = nb_logpmf(dat.y(n), rep.*C, P(8,:));
        if n == N, lw = lw + sero_penalty(S, dat, sero); end
        w = normalise_weights(lw, Np);
        S = S(:, systematic_resample(w));
    end
end

%% =====================================================================
%  Sampling helpers
%% =====================================================================
function q = quantile_simple(x, p)
    % empirical quantiles (no toolbox required)
    x = sort(x(:));  n = numel(x);
    q = zeros(size(p));
    for i = 1:numel(p)
        pos = 1 + (n-1)*p(i);  lo = floor(pos);  hi = ceil(pos);
        q(i) = x(lo) + (pos - lo)*(x(hi) - x(lo));
    end
end

function r = rnbinom_mu(k, mu)
    % negative-binomial draws with mean mu and dispersion k, as a
    % gamma-Poisson mixture (no toolbox required)
    lam = rgamma_vec(k, mu ./ k);
    r = rpois_vec(lam);
end

function g = rgamma_vec(shape, scale)
    % Marsaglia-Tsang gamma sampler, shape >= 1
    d = shape - 1/3;  c = 1/sqrt(9*d);
    g = zeros(size(scale));  todo = true(size(scale));
    while any(todo)
        idx = find(todo);
        z = randn(size(idx));  u = rand(size(idx));
        v = (1 + c*z).^3;
        ok = v > 0 & log(u) < 0.5*z.^2 + d - d*v + d*log(max(v, eps));
        g(idx(ok)) = d * v(ok);
        todo(idx(ok)) = false;
    end
    g = g .* scale;
end

function r = rpois_vec(lam)
    % Poisson draws: inversion for small means, normal approximation for large
    r = zeros(size(lam));
    big = lam > 200;
    r(big) = max(0, round(lam(big) + sqrt(lam(big)) .* randn(1, nnz(big))));
    for i = find(~big)
        L = exp(-lam(i));  kk = 0;  p = rand;  s = L;
        while p > s && kk < 1000
            kk = kk + 1;  L = L * lam(i) / kk;  s = s + L;
        end
        r(i) = kk;
    end
end

%% =====================================================================
%  Model functions (as in dengue_if2.m)
%% =====================================================================
function th = to_trans(nat)
    % natural scale (9 x n) -> transformed scale
    th = nat;
    lg = [1 5 6 8 9];  lt = [2 3 7];
    th(lg,:) = log(nat(lg,:));
    th(lt,:) = log(nat(lt,:) ./ (1 - nat(lt,:)));
end

function nat = from_trans(th)
    nat = th;
    lg = [1 5 6 8 9];  lt = [2 3 7];
    nat(lg,:) = exp(th(lg,:));
    nat(lt,:) = 1 ./ (1 + exp(-th(lt,:)));
end

function S = init_state(P, F)
    % P: 9 x Np natural-scale parameters; returns 13 x Np state
    mu = F.mu; p2 = F.g+mu; p3 = F.th+mu; p4 = F.psi+mu; p5 = F.vphi+mu; p7 = F.rho+mu;
    qE  = F.g*(F.xi*F.th/p3 + (1-F.xi)*F.psi/p4*(1-F.sig+F.sig*F.vphi/p5));
    lam = P(9,:);  piD = P(2,:);
    sn  = mu ./ (lam + mu);
    e   = lam.*sn ./ (p2 - F.chi*lam*F.rho.*(1-piD)*qE ./ (p7*(F.chi*lam + mu)));
    iha = F.xi*F.g*e/p3;  ihs = (1-F.xi)*F.g*e/p4;  h = F.sig*F.psi*ihs/p5;
    Q   = qE*e;  r1 = (1-piD).*Q/p7;  r2 = piD.*Q/mu;  sh = F.rho*r1./(F.chi*lam + mu);
    mut = F.muD;  q = F.epsD + mut;
    Rv  = F.alpha*F.tau/((F.alpha+F.muA)*mut);
    ad  = P(1,:)*(F.alpha+F.muA)/F.muA*(Rv-1);  m0 = F.alpha*ad/mut;
    lD  = F.phiD*F.bD*(F.eta*iha + ihs);
    sd  = m0 ./ (1 + lD/q + F.epsD*lD/(q*mut));  ed = lD.*sd/q;  idd = F.epsD*ed/mut;
    X   = randn(size(lam)) .* P(5,:) ./ sqrt(2*P(6,:));
    L   = zeros(size(lam));            % running integral of the force of infection
    S   = [sn; sh; e; iha; ihs; h; r1; r2; ad; sd; ed; idd; X; L];
end

function [S, C] = advance(S, P, t0, nd, F)
    % advance all particles by nd daily steps (dt = 1/7 week);
    % semi-implicit, positivity-preserving step; exact OU update for X
    sn=S(1,:); sh=S(2,:); e=S(3,:); iha=S(4,:); ihs=S(5,:); h=S(6,:);
    r1=S(7,:); r2=S(8,:); ad=S(9,:); sd=S(10,:); ed=S(11,:); idd=S(12,:); X=S(13,:);
    L=S(14,:);
    dt = 1/7; Ty = 365.25/7;
    mu = F.mu; p2 = F.g+mu; p3 = F.th+mu; p4 = F.psi+mu; p5 = F.vphi+mu; p7 = F.rho+mu;
    mut = F.muD; q = F.epsD + mut;
    Khab = P(1,:); piD = P(2,:);
    a1 = P(3,:).*cos(P(4,:));  b1 = P(3,:).*sin(P(4,:));
    corr = P(5,:).^2 ./ (4*P(6,:));
    ex   = exp(-P(6,:)*dt);
    sdX  = P(5,:) .* sqrt((1 - ex.^2) ./ (2*P(6,:)));
    C = zeros(size(sn));  t = t0;
    for k = 1:nd
        Z   = exp(X - corr);
        phi = F.phiD*(1 + a1*cos(2*pi*t/Ty) + b1*sin(2*pi*t/Ty)) .* Z;
        lH  = phi*F.bH .* idd;
        lD  = phi*F.bD .* (F.eta*iha + ihs);
        ndv = sd + ed + idd;
        Q   = F.th*iha + (1-F.sig)*F.psi*ihs + F.vphi*h;
        C   = C + F.N*(1-F.xi)*F.g*e*dt;
        L   = L + lH*dt;
        sn2  = (sn + mu*dt) ./ (1 + (lH + mu)*dt);
        sh2  = (sh + F.rho*r1*dt) ./ (1 + (F.chi*lH + mu)*dt);
        e2   = (e + lH.*(sn + F.chi*sh)*dt) / (1 + p2*dt);
        iha2 = (iha + F.xi*F.g*e*dt) / (1 + p3*dt);
        ihs2 = (ihs + (1-F.xi)*F.g*e*dt) / (1 + p4*dt);
        h2   = (h + F.sig*F.psi*ihs*dt) / (1 + p5*dt);
        r12  = (r1 + (1-piD).*Q*dt) / (1 + p7*dt);
        r22  = (r2 + piD.*Q*dt) / (1 + mu*dt);
        ad2  = (ad + F.tau*ndv*dt) ./ (1 + (F.alpha + F.muA*(1 + ad./Khab))*dt);
        sd2  = (sd + F.alpha*ad*dt) ./ (1 + (lD + mut)*dt);
        ed2  = (ed + lD.*sd*dt) / (1 + q*dt);
        id2  = (idd + F.epsD*ed*dt) / (1 + mut*dt);
        tot  = sn2 + sh2 + e2 + iha2 + ihs2 + h2 + r12 + r22;
        sn = sn2./tot; sh = sh2./tot; e = e2./tot; iha = iha2./tot;
        ihs = ihs2./tot; h = h2./tot; r1 = r12./tot; r2 = r22./tot;
        ad = ad2; sd = sd2; ed = ed2; idd = id2;
        X = X.*ex + sdX.*randn(size(X));
        t = t + dt;
    end
    S = [sn; sh; e; iha; ihs; h; r1; r2; ad; sd; ed; idd; X; L];
end

function lp = nb_logpmf(y, m, k)
    % negative binomial with mean m and dispersion k (variance m + m^2/k)
    m  = max(m, 1e-6);
    lp = gammaln(y + k) - gammaln(k) - gammaln(y + 1) ...
         + k.*log(k./(k + m)) + y.*log(m./(k + m));
end

function idx = systematic_resample(w)
    % systematic resampling; works when some weights are zero
    Np = numel(w);
    c  = cumsum(w);  c(end) = 1;
    u  = (rand + (0:Np-1)) / Np;
    idx = zeros(1, Np);  j = 1;
    for i = 1:Np
        while u(i) > c(j)
            j = j + 1;
        end
        idx(i) = j;
    end
end

function [w, ll_inc] = normalise_weights(lw, Np)
    % turn log-weights into normalised weights and the likelihood increment;
    % invalid values (NaN) count as zero weight
    lw(isnan(lw)) = -Inf;
    mx = max(lw);
    if ~isfinite(mx)                   % every particle impossible
        w = ones(1, Np) / Np;  ll_inc = -1e6;
        return
    end
    w = exp(lw - mx);  sw = sum(w);
    ll_inc = mx + log(sw/Np);
    w = w / sw;
end

function [ll, ess, ll_data, foi_bar] = pfilter(theta, Np, dat, cov, F, sero)
    % bootstrap particle filter at fixed parameters theta (transformed scale).
    % ll: penalised log-likelihood; ll_data: log-likelihood of the case data;
    % foi_bar: mean force of infection on seronegatives over the fitting period
    P = repmat(from_trans(theta(:)), 1, Np);
    S = init_state(P, F);
    N = numel(dat.y);  ll = 0;  ll_data = 0;  ess = zeros(1, N);
    for n = 1:N
        [S, C] = advance(S, P, dat.tstart(n), dat.ndays(n), F);
        rep = F.prep * (cov(n) > 0.5) .* P(7,:) + F.prep * (cov(n) <= 0.5);
        lw  = nb_logpmf(dat.y(n), rep.*C, P(8,:));
        [w0, inc0] = normalise_weights(lw, Np);
        ll_data = ll_data + inc0;
        if n == N
            Ttot = dat.tstart(end) + dat.ndays(end)/7;
            foi_bar = sum(w0 .* S(14,:)) / Ttot;
            lw = lw + sero_penalty(S, dat, sero);
            [w, ll_inc] = normalise_weights(lw, Np);
        else
            w = w0;  ll_inc = inc0;
        end
        ll  = ll + ll_inc;  ess(n) = 1/sum(w.^2);
        S   = S(:, systematic_resample(w));
    end
end

function [theta, trace] = if2(theta0, Np, Nmif, dat, cov, F, cool50, sero, fixmask, constrain)
    % iterated filtering (IF2, Ionides et al. 2015) on the transformed scale.
    % Perturbations shrink to cool50 of their initial size after 50 iterations.
    rw  = [0.02*ones(8,1); 0];      % random-walk sd; lam0 is an initial-value parameter
    ivp = [zeros(8,1); 0.1];        % perturbation of lam0 at time zero only
    if nargin >= 9                  % parameters held fixed (profile likelihood)
        rw(fixmask) = 0;  ivp(fixmask) = 0;
    end
    N = numel(dat.y);  theta = theta0(:);  trace = zeros(1, Nmif);
    for m = 0:Nmif-1
        c0 = cool50^(m/50);
        T  = theta + (rw + ivp)*c0 .* randn(9, Np);
        if nargin >= 10 && ~isempty(constrain), T = constrain(T); end
        S  = init_state(from_trans(T), F);  ll = 0;
        for n = 1:N
            c = cool50^((m + (n-1)/N)/50);
            T = T + rw*c .* randn(9, Np);
            if nargin >= 10 && ~isempty(constrain), T = constrain(T); end
            P = from_trans(T);
            [S, C] = advance(S, P, dat.tstart(n), dat.ndays(n), F);
            rep = F.prep * (cov(n) > 0.5) .* P(7,:) + F.prep * (cov(n) <= 0.5);
            lw  = nb_logpmf(dat.y(n), rep.*C, P(8,:));
            if n == N
                lw = lw + sero_penalty(S, dat, sero);
            end
            [w, ll_inc] = normalise_weights(lw, Np);
            ll  = ll + ll_inc;
            idx = systematic_resample(w);
            S = S(:, idx);  T = T(:, idx);
        end
        theta = mean(T, 2);  trace(m+1) = ll;
        if nargin >= 10 && ~isempty(constrain), theta = constrain(theta); end
    end
end

function pen = sero_penalty(S, dat, sero)
    % log-penalty tying the mean force of infection on seronegatives over the
    % fitting period to the cohort value; zero if the penalty is switched off
    Ttot = dat.tstart(end) + dat.ndays(end)/7;
    foi  = S(14,:) / Ttot;
    if sero.use
        pen = -0.5 * ((log(foi) - log(sero.target)) / sero.sd).^2;
    else
        pen = zeros(size(foi));
    end
end

function [lme, se] = logmeanexp_se(ll)
    % log of the mean of exp(ll), with a jackknife standard error
    n = numel(ll);  mx = max(ll);
    lme = mx + log(mean(exp(ll - mx)));
    loo = zeros(1, n);
    for i = 1:n
        x = ll([1:i-1, i+1:n]);
        loo(i) = mx + log(mean(exp(x - mx)));
    end
    se = sqrt((n-1)/n * sum((loo - mean(loo)).^2));
end

function [ll, ll_data] = det_loglik(v, det_idx, dat, cov, F, sero)
    % penalised and data log-likelihood of the deterministic model (sigma_X = 0)
    th = zeros(9,1);  th(det_idx) = v;
    th(5) = log(1e-12);  th(6) = 0;          % sigX ~ 0, thX = 1
    P = from_trans(th);
    S = init_state(P, F);  S(13) = 0;  ll = 0;
    for n = 1:numel(dat.y)
        [S, C] = advance(S, P, dat.tstart(n), dat.ndays(n), F);  S(13) = 0;
        rep = F.prep * ((cov(n) > 0.5)*P(7) + (cov(n) <= 0.5));
        ll  = ll + nb_logpmf(dat.y(n), rep*C, P(8));
    end
    ll_data = ll;
    ll = ll + sero_penalty(S, dat, sero);
    if ~isfinite(ll), ll = -1e12; end
end
