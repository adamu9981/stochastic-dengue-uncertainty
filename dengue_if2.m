%% =====================================================================
%  Stochastic dengue model for Thailand: estimation by iterated filtering
%  MATLAB version of dengue_pomp.R (same model, same likelihood)
%
%  Requires MATLAB R2016b or later. Save as dengue_if2.m and run by typing
%  dengue_if2 in the Command Window, from the folder that contains the data.
%  The Parallel Computing Toolbox is optional: if present, the global
%  search runs in parallel (parfor); otherwise it runs serially.
%
%  Parts: 1. data   2. smoke test   3. global search (with evaluation)
%         5. deterministic comparison
%  Switches RUN_SEARCH and RUN_DET turn Parts 3 and 5 on.
%% =====================================================================
function dengue_if2()
clc;
rng(2026);

%% ---- 1. Data ---------------------------------------------------------
D = readtable('thailand_monthly_dengue_2010_2025.csv');
D.month_start = datetime(D.month_start);
D = D(D.month_start <= datetime(2023,12,1), :);          % fit 2010-2023

dat.y      = D.cases(:)';                                  % 1 x 168
dat.ndays  = eomday(year(D.month_start), month(D.month_start))';  % daily steps per month
dat.tstart = [0, cumsum(dat.ndays(1:end-1))] / 7;          % month start, weeks
yr         = year(D.month_start)';
covA = double(yr >= 2020 & yr <= 2022);                    % r_C on 2020-2022
covB = double(yr >= 2021 & yr <= 2022);                    % r_C on 2021-2022

% fixed parameters (Table 4)
F = struct('N',71160187,'mu',0.0002512,'g',1.1864,'xi',0.55,'th',1.0938, ...
    'psi',1.4,'sig',0.055,'vphi',1.638,'chi',0.62,'rho',0.0192,'eta',0.8, ...
    'phiD',2.87,'bH',0.375,'bD',0.375,'tau',21.12362,'alpha',0.56392, ...
    'muA',1.41218,'muD',0.21,'epsD',0.7,'prep',0.132);

% estimated parameters, in this order:
%  1 Khab (log)   2 piD (logit)  3 amp (logit)  4 phase (none)
%  5 sigX (log)   6 thX (log)    7 rC (logit)   8 kNB (log)   9 lam0 (log)
names = {'Khab','piD','amp','phase','sigX','thX','rC','kNB','lam0'};

start_nat = [0.0097, 0.32, 0.39, -3.50, 0.008, 0.02, 0.22, 10, 0.0014];
theta0 = to_trans(start_nat');

% serological penalty: the mean force of infection on seronegatives over the
% fitting period is tied to the Thai cohort value (21% annual infection risk
% in seronegatives, Salje et al. 2018), allowing a twofold range (95%).
sero.use    = true;
sero.target = -log(1 - 0.21)/52;          % 0.00453 per week
sero.sd     = log(2)/1.96;                % twofold range on the log scale

%% ---- 2. Smoke test: run this first ---------------------------------------
tic;
[ll, ess, ll_data, foi] = pfilter(theta0, 1000, dat, covA, F, sero);
fprintf('Smoke test: data log-likelihood %.2f, penalised %.2f, minimum ESS %.1f, %.1f s\n', ...
        ll_data, ll, min(ess), toc);
fprintf('  mean force of infection on seronegatives %.5f per week (target %.5f)\n', foi, sero.target);
% Expected data log-likelihood: about -1622 (the R and Python versions give -1622.4)

tic;
[th_test, trace_test] = if2(theta0, 500, 15, dat, covA, F, 0.5, sero);
fprintf('IF2 test (15 iterations, 500 particles): %.1f s\n', toc);
fprintf('  log-likelihood by iteration: %s\n', mat2str(round(trace_test,1)));
disp(array2table(from_trans(th_test)', 'VariableNames', names));
% (penalised log-likelihood; it should rise over the iterations)

%% ---- 3. Global search ------------------------------------------------------
% Stage 1 (coarse): many starting points, fewer particles and iterations.
% Stage 2 (refine): the best stage-1 results, more particles and iterations.
box = [0.005 0.2;    % Khab (covers both clusters found before)
       0.2   0.9;    % piD
       0.2   0.6;    % amp
      -4.0  -3.0;    % phase
       0.005 0.08;   % sigX
       0.005 0.3;    % thX
       0.2   0.9;    % rC
       3     50;     % kNB
       0.0001 0.04]; % lam0 (covers both clusters found before)

RUN_SEARCH = true;              % global search (Part 3); set to false to rerun only the tests
if RUN_SEARCH
    specs = {covA, covB};  spec_names = {'COVID 2020-2022', 'COVID 2021-2022'};
    n_starts = 24;
    results = table();
    for s = 1:2
        cov = specs{s};
        starts = box(:,1) + (box(:,2)-box(:,1)) .* rand(9, n_starts);
        th1 = zeros(9, n_starts);
        % --- stage 1: Np = 1000, 50 iterations
        parfor j = 1:n_starts
            th1(:,j) = if2(to_trans(starts(:,j)), 1000, 50, dat, cov, F, 0.5, sero);
        end
        ll1 = zeros(1, n_starts);
        parfor j = 1:n_starts
            ll1(j) = pfilter(th1(:,j), 2000, dat, cov, F, sero);
        end
        % --- stage 2: refine the best 6, Np = 2000, 100 iterations
        [~, order] = sort(ll1, 'descend');
        best6 = th1(:, order(1:6));
        th2 = zeros(9, 6); ll2 = zeros(1, 6); se2 = zeros(1, 6);
        lld2 = zeros(1, 6); sed2 = zeros(1, 6); foi2 = zeros(1, 6);
        parfor j = 1:6
            th2(:,j) = if2(best6(:,j), 2000, 100, dat, cov, F, 0.5, sero);
            lls = zeros(1, 10); lld = zeros(1, 10); fo = zeros(1, 10);
            for r = 1:10
                [lls(r), ~, lld(r), fo(r)] = pfilter(th2(:,j), 5000, dat, cov, F, sero);
            end
            [ll2(j), se2(j)]   = logmeanexp_se(lls);
            [lld2(j), sed2(j)] = logmeanexp_se(lld);
            foi2(j) = mean(fo);
        end
        T = array2table(from_trans(th2)', 'VariableNames', names);
        T.loglik_pen = ll2';  T.loglik_pen_se = se2';
        T.loglik_data = lld2'; T.loglik_data_se = sed2';
        T.mean_foi = foi2';
        T.annual_risk = 1 - exp(-52*foi2');
        T.spec = repmat(spec_names(s), 6, 1);
        results = [results; T]; %#ok<AGROW>
        writetable(T, sprintf('if2_sero_results_%d.csv', s));   % saved per specification
    end
    results = sortrows(results, 'loglik_pen', 'descend');
    writetable(results, 'if2_sero_global_results.csv');
    disp(results);
end

%% ---- 5. Deterministic comparison (sigma_X = 0) -----------------------------
% Fits the model without environmental noise, by maximum likelihood on the
% deterministic trajectory; compare its log-likelihood with the stochastic one.
RUN_DET = true;
if RUN_DET
    det_idx = [1 2 3 4 7 8 9];                 % all except sigX and thX
    v0 = theta0(det_idx);
    obj = @(v) -det_loglik(v, det_idx, dat, covA, F, sero);
    opts = optimset('MaxIter', 4000, 'MaxFunEvals', 8000, 'TolX', 1e-5, 'TolFun', 1e-4);
    [v_det, fval] = fminsearch(obj, v0, opts);
    ll_det = -fval;
    [~, ll_det_data] = det_loglik(v_det, det_idx, dat, covA, F, sero);
    fprintf('Deterministic model: penalised log-likelihood %.2f, data log-likelihood %.2f\n', ...
            ll_det, ll_det_data);
    % LR = 2*(loglik_stochastic - ll_det), compared with chi-square(2)
end
end   % of main function dengue_if2

%% =====================================================================
%  Local functions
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

function [theta, trace] = if2(theta0, Np, Nmif, dat, cov, F, cool50, sero)
    % iterated filtering (IF2, Ionides et al. 2015) on the transformed scale.
    % Perturbations shrink to cool50 of their initial size after 50 iterations.
    rw  = [0.02*ones(8,1); 0];      % random-walk sd; lam0 is an initial-value parameter
    ivp = [zeros(8,1); 0.1];        % perturbation of lam0 at time zero only
    N = numel(dat.y);  theta = theta0(:);  trace = zeros(1, Nmif);
    for m = 0:Nmif-1
        c0 = cool50^(m/50);
        T  = theta + (rw + ivp)*c0 .* randn(9, Np);
        S  = init_state(from_trans(T), F);  ll = 0;
        for n = 1:N
            c = cool50^((m + (n-1)/N)/50);
            T = T + rw*c .* randn(9, Np);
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
