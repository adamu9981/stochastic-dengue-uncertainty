%% =====================================================================
%  Asymmetric control costs (revision, Phase 2.1)
%  Run by typing  dengue_cost_sweep  in the Command Window.
%
%  In Section 7.3 the three controls cost the same at full intensity, so the
%  statement that adult mosquito control "leads" may reflect that choice.
%  Here the weekly cost of one control at its maximum is multiplied by a
%  ratio r (the others keep the baseline cost), and the deterministic and
%  expected-cost strategies are re-optimised for each r, with the same
%  quarterly strategy class, filtered state, horizon and random numbers as
%  dengue_control.m. The output shows the ratio at which adult control
%  stops being the most used control.
%  Families of scenarios (SWEEP below):
%    'adult'   adult control r times as costly as the other two (main question)
%    'habitat' habitat reduction r times as costly (optional comparison)
%  Set DO_CVAR = true to also re-optimise the CVaR strategy (slower).
%  Files needed: thailand_monthly_dengue_2010_2025.csv, final_estimates.csv,
%                control_strategies.csv (from dengue_control.m)
%  Output: cost_sweep_results.csv, Fig_cost_sweep.pdf
%% =====================================================================
function dengue_cost_sweep()
clc;  rng(2032);                 % same seed as dengue_control.m
RATIOS  = [1 2 3 5 10];
SWEEP   = {'adult'};             % add 'habitat' for the second family
DO_CVAR = false;

[dat, covA] = load_fit_data();
F = fixed_parameters();
sero.use = true;  sero.target = -log(1 - 0.21)/52;  sero.sd = log(2)/1.96;
par = read_mle('final_estimates.csv');

C.umax = [0.5; 4; 0.21];
C.W    = [1; 10];
cost0  = [1e4; 1e4; 1e4];
C.A    = C.W * F.N;
months = datetime(2024,1,1) + calmonths(0:59);
H.ndays  = eomday(year(months), month(months));
t0 = (datenum(2024,1,1) - datenum(2010,1,1)) / 7;
H.tstart = t0 + [0, cumsum(H.ndays(1:end-1))] / 7;
H.quarter = ceil(month(months) / 3);

% filtered state and samples, drawn exactly as in dengue_control.m
Sfilt  = filter_to_origin(to_trans(par), 8000, dat, covA, F, sero);
pick   = @(M) Sfilt(:, randi(size(Sfilt,2), 1, M));
S_opt  = pick(400);
S_eval = pick(2000);
S_det  = mean(Sfilt, 2);  S_det(13) = 0;
par_det = par;  par_det(5) = 1e-12;

% baseline strategies (r = 1) from dengue_control.m, used as starting points
C.cost = cost0;  C.B = 2 * C.cost ./ C.umax.^2;
TH0 = saved_strategies('control_strategies.csv', 1, C);

crit = {'deterministic', 'expected cost'};
if DO_CVAR, crit{end+1} = 'CVaR 0.9'; end
rows = [];  labels = cell(0, 2);
for f = 1:numel(SWEEP)
    switch SWEEP{f}
        case 'adult',   ic = 3;
        case 'habitat', ic = 2;
    end
    prev = TH0;
    for r = RATIOS
        cost = cost0;  cost(ic) = cost0(ic) * r;
        C.cost = cost;  C.B = 2 * C.cost ./ C.umax.^2;
        fJdet = @(th) mean(policy_cost(th, S_det, par_det, H, F, C, 1));
        fEJ   = @(th) mean(policy_cost(th, S_opt, par, H, F, C, 7));
        fCVaR = @(th) cvar(policy_cost(th, S_opt, par, H, F, C, 7), 0.9);
        tic;
        if r == 1
            TH = TH0(:, 1:numel(crit));          % the published strategies
        else
            th_det = optimise(fJdet, {prev(:,1), TH0(:,1), zeros(12,1)});
            th_E   = optimise(fEJ,   {prev(:,2), th_det});
            TH = [th_det, th_E];
            if DO_CVAR
                TH(:,3) = optimise(fCVaR, {prev(:,3), th_E});
            end
        end
        fprintf('%s control x%g: optimised in %.1f min\n', SWEEP{f}, r, toc/60);
        prev = [TH, TH0(:, size(TH,2)+1:end)];
        for k = 1:numel(crit)
            u = levels(TH(:,k), C);
            U = reshape(u, 4, 3);                          % quarters x controls
            pct = 100 * mean(U, 1) ./ C.umax';             % mean level, % of maximum
            spend = 0.5 * C.B' .* mean(U.^2, 1);           % mean weekly spending per control
            share = 100 * spend / sum(spend);
            [J, cases, ccost] = policy_cost(TH(:,k), S_eval, par, H, F, C, 99);
            [~, lead_level] = max(pct);  [~, lead_spend] = max(share);
            rows = [rows; f, r, k, pct, share, mean(J), cvar(J, 0.9), mean(ccost), ...
                    mean(sum(cases,1))/5, quantile_simple(sum(cases,1)/5, 0.95), ...
                    mean(any(cases > 1e5, 1)), lead_level, lead_spend]; %#ok<AGROW>
            labels(end+1, :) = {SWEEP{f}, crit{k}}; %#ok<AGROW>
            fprintf('  %-14s levels (%% max) u1 %.1f u2 %.1f u3 %.1f | spending share %.0f/%.0f/%.0f%% | E[J] %.4g CVaR %.4g\n', ...
                    crit{k}, pct, share, mean(J), cvar(J, 0.9));
        end
    end
end
T = array2table(rows(:, 2:end), 'VariableNames', {'ratio','criterion_no', ...
    'u1_pct','u2_pct','u3_pct','u1_spend_share','u2_spend_share','u3_spend_share', ...
    'mean_J','CVaR90_J','control_cost','cases_per_year','cases_per_year_q95', ...
    'P_any_year_over_100k','most_used_control','largest_spending_control'});
T.family = labels(:,1);  T.criterion = labels(:,2);
T = T(:, [end-1, end, 1:end-2]);
writetable(T, 'cost_sweep_results.csv');
disp(T);

% the ratio at which adult control is no longer the most used control
for f = 1:numel(SWEEP)
    for k = 1:numel(crit)
        R = rows(rows(:,1) == f & rows(:,3) == k, :);
        lose = R(R(:,end-1) ~= 3, 2);
        if isempty(lose)
            fprintf('%s family, %s strategy: adult control remains the most used control up to ratio %g\n', ...
                    SWEEP{f}, crit{k}, max(RATIOS));
        else
            fprintf('%s family, %s strategy: adult control is no longer the most used control from ratio %g\n', ...
                    SWEEP{f}, crit{k}, min(lose));
        end
    end
end
sweep_figure(rows, RATIOS, SWEEP, 'Fig_cost_sweep.pdf');
fprintf('Saved cost_sweep_results.csv and Fig_cost_sweep.pdf\n');
end   % of main function

function sweep_figure(rows, RATIOS, SWEEP, fname)
    % mean level of each control (% of maximum) in the expected-cost strategy
    % against the cost ratio, one panel per family
    fig = figure('Units', 'centimeters', 'Position', [2 2 9*numel(SWEEP) 8], 'Color', 'w', 'Visible', 'off');
    col = [0.16 0.44 0.69; 0.30 0.62 0.30; 0.84 0.38 0.20];
    for f = 1:numel(SWEEP)
        subplot(1, numel(SWEEP), f);  hold on;
        R = rows(rows(:,1) == f & rows(:,3) == 2, :);
        for c = 1:3
            plot(R(:,2), R(:,3+c), 'o-', 'Color', col(c,:), 'MarkerFaceColor', col(c,:), 'LineWidth', 1.3);
        end
        set(gca, 'XScale', 'log', 'XTick', RATIOS);
        xlabel(sprintf('Cost of %s control relative to the others', SWEEP{f}));
        ylabel('Mean level (% of maximum)');  grid on;  box on;
        legend({'Personal protection','Habitat reduction','Adult control'}, 'Location', 'best', 'Box', 'off');
        title('Expected-cost strategy', 'HorizontalAlignment', 'left');
    end
    save_pdf(fig, fname);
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

function TH = saved_strategies(fname, mult, C)
    % read the quarterly control levels of one cost level and convert them
    % back to the 12 parameters of each strategy (inverse logistic)
    T = readtable(fname);
    T = T(T.cost_mult == mult, :);
    cols = {'deterministic', 'expected_cost', 'CVaR90'};
    umax = repelem(C.umax, 4);
    TH = zeros(12, 3);
    for k = 1:3
        f = T.(cols{k}) ./ umax;
        f = min(max(f, 1e-12), 1 - 1e-12);
        TH(:,k) = log(f ./ (1 - f));
    end
end

function th = optimise(f, starts)
    % Nelder-Mead from each starting point, followed by a restart from its
    % own result (restarts reset the simplex and help it escape stagnation);
    % returns the best point found
    opts = optimset('MaxIter', 3000, 'MaxFunEvals', 3000, 'TolX', 1e-4, ...
                    'TolFun', 1e-6, 'Display', 'off');
    best = inf;  th = starts{1};
    for s = 1:numel(starts)
        x = starts{s};
        for r = 1:2
            [x, fx] = fminsearch(f, x, opts);
        end
        if fx < best, best = fx;  th = x; end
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
