%% =====================================================================
%  Figures of the paper (Sections 4.1, 4.4 and 4.6)
%  Run by typing  dengue_figures  in the Command Window.
%
%  Produces
%    Fig_data_Thailand.pdf  monthly and annual notified cases (Figure 2)
%    Fig_profiles.pdf       profile likelihoods (Section 4.4)
%    Fig_fit.pdf            fit of the stochastic model (Section 4.6)
%    Fig_sensitivity_R0.pdf global sensitivity of R0, PRCC (Section 6.1)
%  and prints the statistics quoted in the text.
%
%  Files needed in the current folder:
%    thailand_monthly_dengue_2010_2025.csv
%    final_estimates.csv                      (from dengue_final_eval.m)
%    profile*_Khab_pen.csv, profile*_piD_pen.csv,
%    profile*_thX_pen.csv, profile3_v_pen.csv (from the profile programs)
%    profile2_Khab_data.csv                   (optional; see below)
%  No toolboxes are required.
%% =====================================================================
function dengue_figures()
clc;  rng(11);

%% ---- data ------------------------------------------------------------------
Dall = readtable('thailand_monthly_dengue_2010_2025.csv');
Dall.month_start = datetime(Dall.month_start);
D = Dall(Dall.month_start <= datetime(2023,12,1), :);
dat.y      = D.cases(:)';
dat.ndays  = eomday(year(D.month_start), month(D.month_start))';
dat.tstart = [0, cumsum(dat.ndays(1:end-1))] / 7;
yr   = year(D.month_start)';
covA = double(yr >= 2020 & yr <= 2022);

F = struct('N',71160187,'mu',0.0002512,'g',1.1864,'xi',0.55,'th',1.0938, ...
    'psi',1.4,'sig',0.055,'vphi',1.638,'chi',0.62,'rho',0.0192,'eta',0.8, ...
    'phiD',2.87,'bH',0.375,'bD',0.375,'tau',21.12362,'alpha',0.56392, ...
    'muA',1.41218,'muD',0.21,'epsD',0.7,'prep',0.132);
names = {'Khab','piD','amp','phase','sigX','thX','rC','kNB','lam0'};

%% ---- Figure 2: the data -------------------------------------------------------
dec = @(d) year(d) + (month(d) - 1)/12;          % decimal year
fig = figure('Position', [100 100 900 600], 'Visible', 'off');
subplot(3,1,[1 2]); hold on;
patch([2020 2023 2023 2020], [0 0 32000 32000], [0.85 0.85 0.85], ...
      'EdgeColor', 'none', 'FaceAlpha', 0.6);
patch([2024 2025.25 2025.25 2024], [0 0 32000 32000], [0.98 0.85 0.65], ...
      'EdgeColor', 'none', 'FaceAlpha', 0.6);
plot(dec(Dall.month_start), Dall.cases, 'Color', [0.12 0.31 0.47], 'LineWidth', 1.3);
xlim([2009.5 2026]);
ylabel('Reported cases per month');  box on;  grid on;
legend({'COVID-19 period', 'Withheld for validation', 'Notified cases'}, ...
       'Location', 'northwest', 'Box', 'off');
title('(A) Monthly dengue cases, Thailand, January 2010 - March 2025', 'HorizontalAlignment', 'left');
subplot(3,1,3);
full = Dall(year(Dall.month_start) <= 2024, :);
[g, yrs] = findgroups(year(full.month_start));
ann = splitapply(@sum, full.cases, g);
b = bar(yrs, ann/1000, 'FaceColor', 'flat');
for j = 1:numel(ann)
    if ann(j) > 80000, b.CData(j,:) = [0.75 0.31 0.30]; else, b.CData(j,:) = [0.50 0.62 0.75]; end
end
ylabel({'Cases per year', '(thousands)'});  xticks(yrs);  grid on;
title('(B) Annual totals, 2010-2024', 'HorizontalAlignment', 'left');
save_pdf(fig, 'Fig_data_Thailand.pdf');
fprintf('Annual totals 2010-2024: mean %.0f, CV %.2f, range %d-%d\n', ...
        mean(ann), std(ann)/mean(ann), min(ann), max(ann));

%% ---- estimates --------------------------------------------------------------------
E = readtable('final_estimates.csv');
E = sortrows(E, 'loglik_pen', 'descend');
mle = [E.Khab(1); E.piD(1); E.amp(1); E.phase(1); E.sigX(1); ...
       E.thX(1); E.rC(1); E.kNB(1); E.lam0(1)];
llmax = E.loglik_pen(1);
near = E(E.loglik_pen >= llmax - 1.92, :);       % precisely evaluated near-optimal fits
fprintf('Maximum penalised log-likelihood %.2f; %d fits within 1.92\n', llmax, height(near));

%% ---- Figure: profile likelihoods ------------------------------------------------------
fig = figure('Position', [100 100 900 700], 'Visible', 'off');
% (A) K: case data only, and with the serological penalty
subplot(2,2,1); hold on;
[xd, yd] = data_only_K_profile();
plot(xd, yd - max(yd), 's--', 'Color', [0.90 0.33 0.05], 'MarkerSize', 5);
[ciK, xs, ys, xp, yp] = smoothed_profile('profile*_Khab_pen.csv', 'log', near.Khab);
draw_profile(xp, yp, xs, ys, ciK, true);
legend({'Case data only', '', 'With serology', ''}, 'Location', 'south', 'Box', 'off');
xlabel('Habitat parameter K');  title('(A) K', 'HorizontalAlignment', 'left');
% (B) pi
subplot(2,2,2);
[ciP, xs, ys, xp, yp] = smoothed_profile('profile*_piD_pen.csv', 'logit', near.piD);
draw_profile(xp, yp, xs, ys, ciP, false);
title('(B) Durable-immunity fraction \pi', 'HorizontalAlignment', 'left');
% (C) v
subplot(2,2,3);
nearv = near.sigX ./ sqrt(2*near.thX);
[ciV, xs, ys, xp, yp] = smoothed_profile('profile3_v_pen.csv', 'log', nearv);
draw_profile(xp, yp, xs, ys, ciV, true);
title('(C) Noise standard deviation v', 'HorizontalAlignment', 'left');
% (D) theta_X
subplot(2,2,4);
[ciT, xs, ys, xp, yp] = smoothed_profile('profile*_thX_pen.csv', 'log', near.thX);
draw_profile(xp, yp, xs, ys, ciT, true);
title('(D) Mean reversion \theta_X (week^{-1})', 'HorizontalAlignment', 'left');
save_pdf(fig, 'Fig_profiles.pdf');
fprintf('95%% intervals: K [%.3f, %.3f]  pi [%.2f, %.2f]  v [%.2f, %.2f]  thX [%.2f, %.2f]\n', ...
        ciK, ciP, ciV, ciT);

%% ---- Figure: fit of the stochastic model -------------------------------------------------
% (A) particle filter at the estimate: one-step-ahead predictive intervals
Np = 4000;  N = numel(dat.y);  kNB = mle(8);
P = repmat(mle, 1, Np);
S = init_state(P, F);
pred = zeros(N, 3);  Zf = zeros(1, N);  ll = 0;
for n = 1:N
    [S, C, Zs] = advance_Z(S, P, dat.tstart(n), dat.ndays(n), F);
    rep = F.prep * ((covA(n) > 0.5)*mle(7) + (covA(n) <= 0.5));
    mu = rep * C;
    draws = rnbinom_mu(kNB, mu);                 % predictive draws
    pred(n,:) = quantile_simple(draws, [0.025 0.5 0.975]);
    lw = nb_logpmf(dat.y(n), mu, kNB);
    [w, inc] = normalise_weights(lw, Np);  ll = ll + inc;
    Zf(n) = sum(w .* Zs);
    S = S(:, systematic_resample(w));
end
cover = mean(dat.y >= pred(:,1)' & dat.y <= pred(:,3)');
fprintf('Particle filter: data log-likelihood %.1f; one-step 95%% coverage %.1f%%\n', ll, 100*cover);

% (B) free simulations from the estimate
nsim = 500;  P2 = repmat(mle, 1, nsim);  S = init_state(P2, F);
sims = zeros(N, nsim);
for n = 1:N
    [S, C] = advance_Z(S, P2, dat.tstart(n), dat.ndays(n), F);
    rep = F.prep * ((covA(n) > 0.5)*mle(7) + (covA(n) <= 0.5));
    sims(n,:) = rnbinom_mu(kNB, rep * C);
end
ann_obs = sum(reshape(dat.y, 12, []), 1);
ann_sim = squeeze(sum(reshape(sims, 12, N/12, nsim), 1));     % years x nsim
cv_sim = std(ann_sim, 0, 1) ./ mean(ann_sim, 1);
fprintf('Annual totals: observed CV %.2f; simulated CV median %.2f [5%%: %.2f, 95%%: %.2f]\n', ...
        std(ann_obs)/mean(ann_obs), median(cv_sim), quantile_simple(cv_sim, 0.05), ...
        quantile_simple(cv_sim, 0.95));

fig = figure('Position', [100 100 900 900], 'Visible', 'off');
x = dec(D.month_start)';
subplot(3,1,1); hold on;
fill([x fliplr(x)], [pred(:,1)' fliplr(pred(:,3)')], [0.62 0.79 0.88], 'EdgeColor', 'none', 'FaceAlpha', 0.7);
plot(x, pred(:,2), 'Color', [0.13 0.44 0.71], 'LineWidth', 1.2);
plot(x, dat.y, 'k.', 'MarkerSize', 8);
ylabel('Cases per month');  grid on;  box on;
legend({'95% one-step-ahead prediction interval', 'Median prediction', 'Notified cases'}, ...
       'Location', 'northwest', 'Box', 'off');
title('(A) Fit: one-month-ahead predictions from the particle filter', 'HorizontalAlignment', 'left');
subplot(3,1,2); hold on;
yrs = 2010:2023;
q = zeros(3, numel(yrs));
for j = 1:numel(yrs), q(:,j) = quantile_simple(ann_sim(j,:), [0.05 0.5 0.95]); end
fill([yrs fliplr(yrs)], [q(1,:) fliplr(q(3,:))]/1000, [0.99 0.82 0.64], 'EdgeColor', 'none', 'FaceAlpha', 0.8);
plot(yrs, q(2,:)/1000, 'Color', [0.90 0.33 0.05], 'LineWidth', 1.2);
plot(yrs, ann_obs/1000, 'ko-', 'MarkerFaceColor', 'k', 'MarkerSize', 4);
ylabel({'Cases per year', '(thousands)'});  xticks(yrs);  grid on;  box on;
legend({'90% of simulated epidemics', 'Median of simulations', 'Observed'}, ...
       'Location', 'northwest', 'Box', 'off');
title('(B) Annual totals in 500 free simulations from the estimate', 'HorizontalAlignment', 'left');
subplot(3,1,3); hold on;
plot(x, ones(size(x)), '--', 'Color', [0.5 0.5 0.5]);
plot(x, Zf, 'Color', [0.19 0.64 0.33], 'LineWidth', 1.2);
ylabel('Filtered mean of Z');  grid on;  box on;
title('(C) Estimated environmental anomaly in transmission', 'HorizontalAlignment', 'left');
save_pdf(fig, 'Fig_fit.pdf');

%% ---- Figure: global sensitivity of R0, PRCC (Section 6.1) ------------------------
% Latin hypercube sample of 2000 parameter sets, each parameter uniform within
% +-25% of its value; partial rank correlation coefficients with R0, 95%
% intervals by Fisher's transformation, p-values from the t distribution.
pn  = {'phiD','bH','bD','K','tau','alpha','muA','muD','epsD','g','xi','th','psi','eta'};
lab = {'\phi_D','\beta_H','\beta_D','K','\tau','\alpha','\mu_A','\mu_D', ...
       '\epsilon_D','\gamma','\xi','\theta','\psi','\eta'};
base = F;  base.K = mle(1);
rng(2034);  Ns = 2000;  Pn = numel(pn);
U = zeros(Ns, Pn);
for j = 1:Pn, U(:,j) = (randperm(Ns)' - 1 + rand(Ns,1)) / Ns; end
Xs = zeros(Ns, Pn);  y = zeros(Ns, 1);
for j = 1:Pn, Xs(:,j) = base.(pn{j}) * (0.75 + 0.5*U(:,j)); end
for i = 1:Ns
    p = base;
    for j = 1:Pn, p.(pn{j}) = Xs(i,j); end
    y(i) = R0_fun(p);
end
Rx = zeros(Ns, Pn);
for j = 1:Pn, Rx(:,j) = rank_vec(Xs(:,j)); end
Ry = rank_vec(y);
r = zeros(1,Pn); lo = r; hi = r; pv = r;
dof = Ns - 2 - (Pn - 1);  se = 1/sqrt(Ns - 3 - (Pn - 1));
for j = 1:Pn
    A  = [ones(Ns,1), Rx(:, setdiff(1:Pn, j))];
    rx = Rx(:,j) - A*(A\Rx(:,j));   ry = Ry - A*(A\Ry);
    c  = corrcoef(rx, ry);  r(j) = c(1,2);
    t  = r(j)*sqrt(dof/(1 - r(j)^2));
    pv(j) = betainc(dof/(dof + t^2), dof/2, 0.5);        % two-sided p-value
    z = atanh(r(j));  lo(j) = tanh(z - 1.96*se);  hi(j) = tanh(z + 1.96*se);
end
fprintf('PRCC of R0 (R0 over the sample: %.2f-%.2f, 2.5-97.5%%):\n', ...
        quantile_simple(y, 0.025), quantile_simple(y, 0.975));
for j = 1:Pn
    fprintf('  %-6s %+.3f [%+.3f, %+.3f]  p = %.1e\n', pn{j}, r(j), lo(j), hi(j), pv(j));
end
fig = figure('Units', 'centimeters', 'Position', [2 2 20 9.5], 'Color', 'w', 'Visible', 'off');
ax = axes(fig);  hold(ax, 'on');
xb = 1:Pn;  pos = r >= 0;
b1 = bar(ax, xb(pos),  r(pos),  0.62, 'FaceColor', [0.22 0.59 0.81], 'EdgeColor', [0.11 0.37 0.54]);
b2 = bar(ax, xb(~pos), r(~pos), 0.62, 'FaceColor', [0.84 0.42 0.42], 'EdgeColor', [0.56 0.20 0.20]);
errorbar(ax, xb, r, r - lo, hi - r, 'k', 'LineStyle', 'none', 'LineWidth', 0.9, 'CapSize', 6);
for j = 1:Pn
    if pv(j) < 0.01
        if r(j) >= 0
            text(ax, j, hi(j) + 0.03, '***', 'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom');
        else
            text(ax, j, lo(j) - 0.05, '***', 'HorizontalAlignment', 'center', 'VerticalAlignment', 'top');
        end
    end
end
plot(ax, [0.4 Pn + 0.6], [0 0], 'k--', 'LineWidth', 0.8);
set(ax, 'XTick', xb, 'XTickLabel', lab, 'TickLabelInterpreter', 'tex', 'FontSize', 11, ...
    'Box', 'on', 'YGrid', 'on', 'GridAlpha', 0.2);
xlim(ax, [0.4 Pn + 0.6]);  ylim(ax, [-1.18 1.12]);
ylabel(ax, 'PRCC with R_0');
legend(ax, [b1 b2], {'Positive PRCC', 'Negative PRCC'}, 'Location', 'southeast');
save_pdf(fig, 'Fig_sensitivity_R0.pdf');
fprintf('Figures saved.\n');
end   % of main function

function rk = rank_vec(x)
    % ranks of a vector (the sampled values are continuous, so without ties)
    [~, idx] = sort(x(:));  rk = zeros(numel(x), 1);  rk(idx) = (1:numel(x))';
end

function R0 = R0_fun(p)
    % basic reproduction number at the mean biting rate (equation for R0)
    mu = p.mu;  mut = p.muD;  q = p.epsD + mut;
    Rv = p.alpha*p.tau/((p.alpha + p.muA)*mut);
    m0 = p.alpha*p.K*(p.alpha + p.muA)/p.muA*(Rv - 1)/mut;
    p2 = p.g + mu;  p3 = p.th + mu;  p4 = p.psi + mu;
    R0 = p.phiD*sqrt(p.bH*p.bD*m0/mut * p.epsD/q * p.g/p2*(p.eta*p.xi/p3 + (1 - p.xi)/p4));
end

%% =====================================================================
%  Helpers for the figures
%% =====================================================================
function save_pdf(fig, name)
    try
        exportgraphics(fig, name, 'ContentType', 'vector');
    catch
        set(fig, 'PaperPositionMode', 'auto');  print(fig, name, '-dpdf', '-bestfit');
    end
    close(fig);
end

function [x, y] = data_only_K_profile()
    % case-data-only profile of K: best fit at each grid value. Read from
    % profile2_Khab_data.csv if present; otherwise the values printed by
    % dengue_profile2.m (best of the upward and downward sweeps) are used.
    if isfile('profile2_Khab_data.csv')
        T = readtable('profile2_Khab_data.csv');
        [v, ~, k] = unique(round(T.value, 5));
        x = v';  y = accumarray(k, T.loglik, [], @max)';
    else
        x = [0.003 0.004216 0.005924 0.008325 0.0117 0.01644 0.0231 0.03246 ...
             0.04562 0.06411 0.09009 0.1266 0.1779 0.25];
        y = [-1410.2 -1394.6 -1385.2 -1394.8 -1397.0 -1396.0 -1398.0 -1402.6 ...
             -1400.5 -1396.9 -1396.7 -1394.9 -1395.0 -1398.2];
    end
end

function [ci, xs, ys, xp, yp] = smoothed_profile(pattern, scale, near_vals)
    % envelope of all profile runs matching the pattern (best fit at each
    % grid value), a local quadratic smooth on the transformed scale, and the
    % 95% interval: values whose smoothed profile lies within 1.92 of its
    % maximum, widened to include the precisely evaluated near-optimal fits
    files = dir(pattern);  V = [];  L = [];
    for f = 1:numel(files)
        T = readtable(files(f).name);
        V = [V; round(T.value, 5)];  L = [L; T.loglik]; %#ok<AGROW>
    end
    [v, ~, k] = unique(V);  l = accumarray(k, L, [], @max);
    keep = l > max(l) - 40;  v = v(keep);  l = l(keep);
    switch scale
        case 'log',   tr = @log;  itr = @exp;
        case 'logit', tr = @(z) log(z./(1-z));  itr = @(z) 1./(1+exp(-z));
    end
    zg = linspace(min(tr(v)), max(tr(v)), 300);
    s  = loess_quadratic(tr(v), l, zg, 0.6);
    smax = max(s);
    inside = s >= smax - 1.92;
    ci = [min(itr(zg(inside))), max(itr(zg(inside)))];
    ci = [min(ci(1), min(near_vals)), max(ci(2), max(near_vals))];
    xs = itr(zg);  ys = s - smax;  xp = v';  yp = l' - smax;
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

function draw_profile(xp, yp, xs, ys, ci, logx)
    hold on;
    yl = [-35 3];
    patch([ci(1) ci(2) ci(2) ci(1)], [yl(1) yl(1) yl(2) yl(2)], [0.78 0.86 0.94], ...
          'EdgeColor', 'none', 'FaceAlpha', 0.5);
    plot(xp, yp, 'o', 'Color', [0.13 0.44 0.71], 'MarkerFaceColor', [0.13 0.44 0.71], 'MarkerSize', 4);
    plot(xs, ys, '-', 'Color', [0.13 0.44 0.71], 'LineWidth', 1.3);
    plot(xlim, [-1.92 -1.92], 'r--');
    ylim(yl);  grid on;  box on;
    ylabel({'Profile log-likelihood', '(relative to maximum)'});
    if logx, set(gca, 'XScale', 'log'); end
end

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

function [S, C, Zs] = advance_Z(S, P, t0, nd, F)
    % as advance, also returning the mean of Z over the month
    [S, C, Zs] = advance(S, P, t0, nd, F);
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

function [S, C, Zs] = advance(S, P, t0, nd, F)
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
    C = zeros(size(sn));  Zs = zeros(size(sn));  t = t0;
    for k = 1:nd
        Z   = exp(X - corr);
        Zs  = Zs + Z/nd;                   % mean of Z over the month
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
