%% =====================================================================
%  Sensitivity of the estimates to the fixed assumptions (Section 6)
%  Run by typing  dengue_sensitivity  in the Command Window.
%
%  For each scenario, one assumption is changed, the model is refitted
%  (IF2 from the main estimate and two perturbations of it), the
%  likelihood is evaluated, and the deterministic model is refitted under
%  the same assumption for the likelihood-ratio test of the noise.
%  Output: sensitivity_results.csv
%  Files needed: thailand_monthly_dengue_2010_2025.csv, final_estimates.csv
%% =====================================================================
function dengue_sensitivity()
clc;  rng(2031);

D = readtable('thailand_monthly_dengue_2010_2025.csv');
D.month_start = datetime(D.month_start);
D = D(D.month_start <= datetime(2023,12,1), :);
dat.y      = D.cases(:)';
dat.ndays  = eomday(year(D.month_start), month(D.month_start))';
dat.tstart = [0, cumsum(dat.ndays(1:end-1))] / 7;
yr   = year(D.month_start)';
covA = double(yr >= 2020 & yr <= 2022);
covB = double(yr >= 2021 & yr <= 2022);

F0 = struct('N',71160187,'mu',0.0002512,'g',1.1864,'xi',0.55,'th',1.0938, ...
    'psi',1.4,'sig',0.055,'vphi',1.638,'chi',0.62,'rho',0.0192,'eta',0.8, ...
    'phiD',2.87,'bH',0.375,'bD',0.375,'tau',21.12362,'alpha',0.56392, ...
    'muA',1.41218,'muD',0.21,'epsD',0.7,'prep',0.132,'etaH',0);
names = {'Khab','piD','amp','phase','sigX','thX','rC','kNB','lam0'};
risk2foi = @(r) -log(1 - r)/52;
sero0.use = true;  sero0.target = risk2foi(0.21);  sero0.sd = log(2)/1.96;

E = readtable('final_estimates.csv');  E = sortrows(E, 'loglik_pen', 'descend');
mle = [E.Khab(1); E.piD(1); E.amp(1); E.phase(1); E.sigX(1); ...
       E.thX(1); E.rC(1); E.kNB(1); E.lam0(1)];

% ---- scenarios: {name, field changes to F, serological risk, tolerance factor, COVID spec}
%  Revision: the last four rows vary the susceptibility of seropositives
%  (0.52-0.76, the range implied by Salje et al. 2018) and the duration of
%  cross-protection (6 months and 2 years; 1 year in the main analysis).
S = {
  'Main analysis (same search)',          {},                     0.21, 2, 'A';
  'Serological target 15% per year',      {},                     0.15, 2, 'A';
  'Serological target 30% per year',      {},                     0.30, 2, 'A';
  'Serological tolerance fourfold',       {},                     0.21, 4, 'A';
  'Reporting probability 0.10',           {'prep', 0.10},         0.21, 2, 'A';
  'Reporting probability 0.20',           {'prep', 0.20},         0.21, 2, 'A';
  'Inapparent fraction 0.75',             {'xi', 0.75},           0.21, 2, 'A';
  'Asymptomatic infectiousness 1.0',      {'eta', 1.0},           0.21, 2, 'A';
  'Asymptomatic infectiousness 0.5',      {'eta', 0.5},           0.21, 2, 'A';
  'Hospital transmission 0.5',            {'etaH', 0.5},          0.21, 2, 'A';
  'COVID factor on 2021-2022 only',       {},                     0.21, 2, 'B';
  'Secondary susceptibility 0.52',        {'chi', 0.52},          0.21, 2, 'A';
  'Secondary susceptibility 0.76',        {'chi', 0.76},          0.21, 2, 'A';
  'Cross-protection 6 months',            {'rho', 1/26},          0.21, 2, 'A';
  'Cross-protection 2 years',             {'rho', 1/104},         0.21, 2, 'A'};

out = [];
for s = 1:size(S, 1)
    F = F0;  ch = S{s,2};
    for c = 1:2:numel(ch), F.(ch{c}) = ch{c+1}; end
    sero = sero0;  sero.target = risk2foi(S{s,3});  sero.sd = log(S{s,4})/1.96;
    if S{s,5} == 'A', cov = covA; else, cov = covB; end
    tic;
    % --- refit the stochastic model
    starts = {mle, jitter(mle), jitter(mle)};
    th = zeros(9,3);  ll = zeros(1,3);
    parfor j = 1:3
        thj = if2(to_trans(starts{j}), 1000, 60, dat, cov, F, 0.5, sero);
        lls = zeros(1,3);
        for r = 1:3, lls(r) = pfilter(thj, 2000, dat, cov, F, sero); end
        th(:,j) = thj;  ll(j) = logmeanexp_se(lls);
    end
    [~, jb] = max(ll);  theta = th(:,jb);
    lp = zeros(1,5);  ld = zeros(1,5);  fo = zeros(1,5);
    parfor r = 1:5
        [lp(r), ~, ld(r), fo(r)] = pfilter(theta, 3000, dat, cov, F, sero);
    end
    llp = logmeanexp_se(lp);  lld = logmeanexp_se(ld);  foi = mean(fo);
    % --- refit the deterministic model under the same assumption
    det_idx = [1 2 3 4 7 8 9];
    obj = @(v) -det_loglik(v, det_idx, dat, cov, F, sero);
    opts = optimset('MaxIter', 3000, 'MaxFunEvals', 6000, 'TolX', 1e-5, 'TolFun', 1e-4, 'Display', 'off');
    v0 = to_trans(mle);  [~, fval] = fminsearch(obj, v0(det_idx), opts);
    ll_det = -fval;
    par = from_trans(theta);
    R0 = R0_const(par, F);
    out = [out; s, llp, lld, par', par(5)/sqrt(2*par(6)), R0, ...
           1 - exp(-52*foi), 2*(llp - ll_det)]; %#ok<AGROW>
    fprintf('%-38s loglik %.1f  K %.3f  R0 %.2f  pi %.2f  v %.2f  thX %.2f  LR %.0f  (%.1f min)\n', ...
            S{s,1}, llp, par(1), R0, par(2), par(5)/sqrt(2*par(6)), par(6), ...
            2*(llp - ll_det), toc/60);
end
T = array2table(out, 'VariableNames', [{'scenario','loglik_pen','loglik_data'}, names, ...
                                        {'v','R0','annual_risk','LR_noise'}]);
T.name = S(:,1);
T = movevars(T, 'name', 'After', 'scenario');
writetable(T, 'sensitivity_results.csv');
disp(T(:, {'name','loglik_pen','Khab','R0','piD','v','thX','rC','annual_risk','LR_noise'}));
end   % of main function

function p = jitter(p)
    % multiplicative perturbation of a natural-scale estimate, keeping the
    % phase and the probabilities inside their ranges
    ph = p(4);
    p = p .* exp(0.1*randn(9,1));
    p(4) = ph;  p([2 3 7]) = min(p([2 3 7]), 0.99);
end

function R0 = R0_const(par, F)
    % basic reproduction number at the mean biting rate, no control
    mu = F.mu;  mut = F.muD;  q = F.epsD + mut;
    Rv = F.alpha*F.tau/((F.alpha + F.muA)*mut);
    m0 = F.alpha*par(1)*(F.alpha + F.muA)/F.muA*(Rv - 1)/mut;
    p2 = F.g + mu;  p3 = F.th + mu;  p4 = F.psi + mu;  p5 = F.vphi + mu;
    B  = F.g/p2*(F.eta*F.xi/p3 + (1 - F.xi)/p4 + (1 - F.xi)*F.sig*F.psi*F.etaH/(p4*p5));
    R0 = F.phiD*sqrt(F.bH*F.bD*m0/mut * F.epsD/q * B);
end

%% =====================================================================
%  Model functions (as in dengue_if2.m, with optional hospital transmission etaH)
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
    lD  = F.phiD*F.bD*(F.eta*iha + ihs + F.etaH*h);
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
        lD  = phi*F.bD .* (F.eta*iha + ihs + F.etaH*h);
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
