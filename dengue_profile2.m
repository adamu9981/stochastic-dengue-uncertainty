%% =====================================================================
%  Profile likelihoods, improved version (Section 4.4)
%  Run by typing  dengue_profile2  in the Command Window.
%
%  Improvements over dengue_profile.m:
%   1. warm starts: the grid is swept upwards and then downwards, and each
%      value starts from the best fit at the neighbouring value, so that
%      optimisation errors do not accumulate;
%   2. longer runs (70 iterations, 1200 particles);
%   3. the stationary standard deviation of the noise, v = sigX/sqrt(2 thX),
%      is profiled instead of sigX, because the data identify v.
%% =====================================================================
function dengue_profile2()
clc;  rng(2028);

%% ---- data -------------------------------------------------------------------
D = readtable('thailand_monthly_dengue_2010_2025.csv');
D.month_start = datetime(D.month_start);
D = D(D.month_start <= datetime(2023,12,1), :);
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
sero.use = true;  sero.target = -log(1 - 0.21)/52;  sero.sd = log(2)/1.96;

%% ---- best penalised estimate ---------------------------------------------------
R = readtable('if2_sero_global_results.csv');
R = R(strcmp(R.spec, 'COVID 2020-2022'), :);
R = sortrows(R, 'loglik_pen', 'descend');
best_nat = [R.Khab(1); R.piD(1); R.amp(1); R.phase(1); R.sigX(1); ...
            R.thX(1); R.rC(1); R.kNB(1); R.lam0(1)];
best_ll = R.loglik_pen(1);
fprintf('Best penalised estimate: loglik_pen = %.1f\n', best_ll);

box = [0.005 0.2; 0.2 0.97; 0.2 0.6; -4.0 -3.0; 0.05 0.5; ...
       0.05 1.0; 0.6 1.0; 30 500; 0.0001 0.04];

%% ---- profiles ---------------------------------------------------------------------
%  name, grid (natural scale), serological penalty, compute interval
%  'v' is the stationary standard deviation sigX/sqrt(2 thX)
profiles = {
    'Khab', exp(linspace(log(0.003), log(0.25), 14)), true,  true;
    'Khab', exp(linspace(log(0.003), log(0.25), 14)), false, false;   % shows the two modes
    'piD',  [linspace(0.55, 0.95, 11), 0.97, 0.99],   true,  true;
    'v',    exp(linspace(log(0.10), log(0.60), 10)),  true,  true;
    'thX',  exp(linspace(log(0.03), log(1.5), 10)),   true,  true};
% ---- settings of the three successive rounds reported in the paper ----
%  ROUND = 2: all five profiles, random restarts, seeded in the revision  -> profile2_*
%  ROUND = 3: pi, v and theta_X, seeded from earlier fits (20% window)  -> profile3_*
%             (theta_X added in the revision: one round left it unconverged)
%  ROUND = 4: K (penalised) and pi, seeded (pi window +-0.025)  -> profile4_*
%  Run the rounds in this order: each seeds the next.
ROUND = 2;          % run with 2, then 3, then 4
switch ROUND
    case 2, RUN = [true; true; true; true; true];    SEED_FROM_POOL = true;   PI_WINDOW = 'relative';   % revision: seeded
    case 3, RUN = [false; false; true; true; true];  SEED_FROM_POOL = true;   PI_WINDOW = 'relative';   % revision: theta_X added
    case 4, RUN = [true; false; true; false; false]; SEED_FROM_POOL = true;   PI_WINDOW = 'absolute';
end
if ROUND == 2, profiles{3,2} = linspace(0.55, 0.92, 10); end   % pi grid used in round 2
PREFIX = sprintf('profile%d_', ROUND);
% Seeding: start each grid value also from the best fits already found in
% earlier runs (profile*_pen.csv and the global search), so that solutions
% along the ridge in (K, pi) cannot be missed.
if SEED_FROM_POOL
    pool = build_pool(names);
    fprintf('Seed pool: %d earlier fits, best %.1f\n', size(pool.nat,2), max(pool.ll));
else
    pool = [];
end

Np_if2 = 1200;  Nmif = 70;  Np_eval = 2000;  n_eval = 4;

for pr = 1:size(profiles, 1)
    if ~RUN(pr), continue; end
    pname = profiles{pr,1};  gvals = profiles{pr,2};
    s = sero;  s.use = profiles{pr,3};  do_ci = profiles{pr,4};
    tag = sprintf('%s_%s', pname, ternary(s.use, 'pen', 'data'));
    G = numel(gvals);
    fprintf('\nProfile %s: %d values, upward and downward sweeps\n', tag, G);

    % how the profiled quantity is held fixed
    if strcmp(pname, 'v')
        fixmask = false(9,1);  fixmask(5) = true;     % sigX follows thX
    else
        p = find(strcmp(names, pname));
        fixmask = false(9,1);  fixmask(p) = true;
    end
    constr_for = @(val) make_constraint(pname, val);

    bestT = nan(9, G);  bestL = -inf(1, G);  allrows = [];
    tic;
    for pass = 1:2
        order = 1:G;  if pass == 2, order = G:-1:1; end
        prev = [];
        for gi = order
            val = gvals(gi);
            % starting points. Upward pass: neighbour's best, global best,
            % and either the best earlier fits near this value (pool) or a
            % random start. Downward pass: the neighbour's best only.
            starts = {};
            if ~isempty(prev), starts{end+1} = prev; end
            if pass == 1
                starts{end+1} = best_nat;
                if SEED_FROM_POOL
                    seeds = pool_seeds(pool, pname, val, names, PI_WINDOW);
                    for q = 1:size(seeds, 2), starts{end+1} = seeds(:,q); end
                else
                    starts{end+1} = box(:,1) + (box(:,2)-box(:,1)) .* rand(9,1);
                end
            end
            if isempty(starts)          % first value of the downward pass
                prev = bestT(:,gi);  continue
            end
            ns = numel(starts);
            th = zeros(9, ns);  llp = zeros(1, ns);  lld = zeros(1, ns);  se = zeros(1, ns);
            con = constr_for(val);
            parfor k = 1:ns
                st = set_profiled(starts{k}, pname, val, names);
                thk = if2(to_trans(st), Np_if2, Nmif, dat, covA, F, 0.5, s, fixmask, con);
                lls = zeros(1, n_eval);  lds = zeros(1, n_eval);
                for r = 1:n_eval
                    [lls(r), ~, lds(r)] = pfilter(thk, Np_eval, dat, covA, F, s);
                end
                [llp(k), se(k)] = logmeanexp_se(lls);
                lld(k) = logmeanexp_se(lds);
                th(:,k) = thk;
            end
            [mx, kb] = max(llp);
            if mx > bestL(gi), bestL(gi) = mx;  bestT(:,gi) = from_trans(th(:,kb)); end
            prev = bestT(:,gi);
            nat = from_trans(th);
            allrows = [allrows; repmat(val,ns,1), repmat(pass,ns,1), nat', ...
                       llp', se', lld']; %#ok<AGROW>
            fprintf('  pass %d, value %.4g: best %.1f\n', pass, val, bestL(gi));
        end
    end
    fprintf('  done in %.1f min\n', toc/60);

    T = array2table(allrows, 'VariableNames', ...
        [{'value','pass'}, names, {'loglik','loglik_se','loglik_data'}]);
    T.v = T.sigX ./ sqrt(2*T.thX);
    writetable(T, sprintf('%s%s.csv', PREFIX, tag));

    if max(bestL) < best_ll - 2 && s.use
        fprintf('  WARNING: profile maximum %.1f is below the global best %.1f\n', ...
                max(bestL), best_ll);
    end

    % --- interval: quadratic fit near the maximum of the profile envelope
    fig = figure('Visible', 'off');
    plot(T.value, T.loglik, '.', 'Color', [0.7 0.7 0.7]); hold on;
    plot(gvals, bestL, 'ko-', 'MarkerFaceColor', 'k');
    if do_ci
        [ci, xg, prof] = envelope_ci(gvals, bestL, pname);
        plot(xg, prof, 'b-', 'LineWidth', 1.2);
        fprintf('  95%% interval for %s: [%.4g, %.4g]\n', pname, ci(1), ci(2));
    end
    yl = max(bestL) - 1.92;  plot(xlim, [yl yl], 'r--');
    if ~strcmp(pname, 'piD'), set(gca, 'XScale', 'log'); end
    xlabel(pname);  ylabel('profile log-likelihood');
    ylim([max(bestL) - 40, max(bestL) + 3]);
    set(gca, 'XGrid', 'on', 'YGrid', 'on');  title(strrep(tag, '_', ' '));
    try
        exportgraphics(fig, sprintf('%s%s.pdf', PREFIX, tag));
    catch
        saveas(fig, sprintf('%s%s.pdf', PREFIX, tag));
    end
    close(fig);
end
end   % of main function

function pool = build_pool(names)
    % collect all penalised fits from earlier runs
    files = [dir('profile4_*_pen.csv'); dir('profile3_*_pen.csv'); ...
             dir('profile2_*_pen.csv'); dir('profile_*_pen.csv')];
    nat = [];  ll = [];
    for f = 1:numel(files)
        T = readtable(files(f).name);
        if ~ismember('loglik', T.Properties.VariableNames), continue; end
        X = zeros(9, height(T));
        for j = 1:9, X(j,:) = T.(names{j})'; end
        nat = [nat, X];  ll = [ll, T.loglik']; %#ok<AGROW>
    end
    if isfile('if2_sero_global_results.csv')
        T = readtable('if2_sero_global_results.csv');
        X = zeros(9, height(T));
        for j = 1:9, X(j,:) = T.(names{j})'; end
        nat = [nat, X];  ll = [ll, T.loglik_pen'];
    end
    % revision: also the precisely evaluated fits (dengue_final_eval.m and
    % dengue_reestimate.m), which include the current estimate
    efiles = {'final_estimates.csv', 'final_estimates_v2.csv'};
    for f = 1:numel(efiles)
        if ~isfile(efiles{f}), continue; end
        T = readtable(efiles{f});
        X = zeros(9, height(T));
        for j = 1:9, X(j,:) = T.(names{j})'; end
        nat = [nat, X];  ll = [ll, T.loglik_pen']; %#ok<AGROW>
    end
    ok = all(isfinite(nat), 1) & isfinite(ll) & nat(8,:) > 1;   % drop failed fits
    pool.nat = nat(:, ok);  pool.ll = ll(ok);
    pool.v = pool.nat(5,:) ./ sqrt(2*pool.nat(6,:));
end

function seeds = pool_seeds(pool, pname, val, names, pi_window)
    % the best earlier fit whose profiled quantity is close to val, and the
    % best earlier fit overall. For pi the window is absolute (0.025), so
    % that fits on the ridge near pi = 1 are found; otherwise 20% of val.
    if strcmp(pname, 'v'), q = pool.v; else, q = pool.nat(strcmp(names, pname), :); end
    if strcmp(pname, 'piD') && strcmp(pi_window, 'absolute')
        near = abs(q - val) <= 0.025;
    else
        near = abs(q - val) <= 0.2*val;
    end
    seeds = [];
    if any(near)
        idx = find(near);  [~, k] = max(pool.ll(idx));
        seeds = pool.nat(:, idx(k));
    end
    [~, k] = max(pool.ll);
    seeds = [seeds, pool.nat(:, k)];
end

function out = ternary(c, a, b)
    if c, out = a; else, out = b; end
end

function nat = set_profiled(nat, pname, val, names)
    % put the profiled value into a natural-scale parameter vector
    if strcmp(pname, 'v')
        nat(5) = val * sqrt(2*nat(6));            % sigX = v sqrt(2 thX)
    else
        nat(strcmp(names, pname)) = val;
    end
end

function con = make_constraint(pname, val)
    % for the profile of v, keep sigX = v sqrt(2 thX) on the transformed
    % scale: log sigX = log v + log(2)/2 + log(thX)/2
    if strcmp(pname, 'v')
        con = @(T) [T(1:4,:); log(val) + log(2)/2 + T(6,:)/2; T(6:end,:)];
    else
        con = [];
    end
end

function [ci, xg, prof] = envelope_ci(x, y, pname)
    % quadratic fit on a transformed scale to the envelope points within
    % 10 units of the maximum; 95% interval where the fit is within 1.92
    if strcmp(pname, 'piD')
        tr = @(z) log(z./(1-z));  itr = @(z) 1./(1+exp(-z));
    else
        tr = @log;  itr = @exp;
    end
    keep = isfinite(y) & y >= max(y) - 10;
    if nnz(keep) < 3, keep = isfinite(y); end
    c = polyfit(tr(x(keep)), y(keep), 2);
    zg = linspace(min(tr(x(keep))), max(tr(x(keep))), 400);
    prof = polyval(c, zg);  xg = itr(zg);
    inside = prof >= max(prof) - 1.92;
    ci = [min(xg(inside)), max(xg(inside))];
    if c(1) >= 0, ci = [NaN NaN]; end
    if ci(1) <= min(xg) + eps || ci(2) >= max(xg) - eps
        warning('Interval reaches the edge of the fitted range: widen the grid.');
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
