%% =====================================================================
%  Unrestricted deterministic optimal control by the forward-backward sweep
%  (revision, Phase 2.2). Run by typing  dengue_fbs  in the Command Window.
%
%  Solves the optimality system of Theorem 7.2 (state equations forward,
%  adjoint system of Supplementary Section S3 backward, controls from (25))
%  on the daily grid, 2024-2028, with controls constant within each week, from the same mean filtered state at the
%  end of 2023 as the deterministic strategy of dengue_control.m, at the
%  three control-cost levels. It reports
%    - the cost J of the unrestricted optimum against that of the quarterly
%      deterministic strategy (the loss due to the quarterly restriction);
%    - a gradient check of the adjoint system against finite differences;
%    - optionally (EVAL_STOCH), the unrestricted strategy evaluated on the
%      2000 stochastic epidemics of Table 7 (same random numbers);
%    - the effective reproduction number at the start of 2024, which
%      explains why moderate control has a large effect (Section 7.3).
%  Files needed: thailand_monthly_dengue_2010_2025.csv, final_estimates.csv,
%                control_strategies.csv (from dengue_control.m)
%  Output: fbs_summary.csv, fbs_controls.csv, Fig_fbs.pdf
%% =====================================================================
function dengue_fbs()
clc;  rng(2032);                 % same seed as dengue_control.m
EVAL_STOCH = true;               % evaluate on the 2000 stochastic epidemics

[dat, covA] = load_fit_data();
F = fixed_parameters();
sero.use = true;  sero.target = -log(1 - 0.21)/52;  sero.sd = log(2)/1.96;
par = read_mle('final_estimates.csv');

% control settings and horizon, as in dengue_control.m
C.umax = [0.5; 4; 0.21];
C.W    = [1; 10];
cost0  = [1e4; 1e4; 1e4];
C.A    = C.W * F.N;
C.block = 7;       % unrestricted controls are constant within each week
months = datetime(2024,1,1) + calmonths(0:59);
H.ndays  = eomday(year(months), month(months));
t0 = (datenum(2024,1,1) - datenum(2010,1,1)) / 7;
H.tstart = t0 + [0, cumsum(H.ndays(1:end-1))] / 7;
H.quarter = ceil(month(months) / 3);
qday = repelem(H.quarter, H.ndays);          % quarter of each day
nd   = numel(qday);
tday = t0 + (0:nd-1) / 7;                    % start of each day, in weeks

% filtered state at the end of 2023, drawn exactly as in dengue_control.m
Sfilt  = filter_to_origin(to_trans(par), 8000, dat, covA, F, sero);
pick   = @(M) Sfilt(:, randi(size(Sfilt,2), 1, M));
S_opt  = pick(400);  %#ok<NASGU>  (drawn only to keep the random numbers aligned)
S_eval = pick(2000);
S_det  = mean(Sfilt, 2);  S_det(13) = 0;
par_det = par;  par_det(5) = 1e-12;

% ---- effective reproduction number at the origin ---------------------------
p = F;  p.K = par(1);  R0 = R0_fun(p);
m0 = F.alpha*par(1)*(F.alpha + F.muA)/F.muA*(F.alpha*F.tau/((F.alpha + F.muA)*F.muD) - 1)/F.muD;
Re = R0 * sqrt((S_det(1) + F.chi*S_det(2)) * S_det(10)/m0);
fprintf('R0 = %.2f; susceptible fraction sn + chi*sh = %.3f at the end of 2023\n', ...
        R0, S_det(1) + F.chi*S_det(2));
fprintf('Effective reproduction number at the mean biting rate: %.2f; at the seasonal peak: %.2f\n', ...
        Re, Re*(1 + par(3)));

rows = [];  CTRL = [];
for mult = [1 3 10]
    C.cost = cost0 * mult;  C.B = 2 * C.cost ./ C.umax.^2;
    TH = saved_strategies('control_strategies.csv', mult, C);
    Uq = quarterly_to_daily(levels(TH(:,1), C), qday);       % quarterly deterministic
    [Jq, ~, oq] = forward_daily(S_det, par_det, tday, F, C, Uq);

    % gradient check at the quarterly strategy (once per cost level)
    [~, X] = forward_daily(S_det, par_det, tday, F, C, Uq);
    L = backward_daily(X, par_det, tday, F, C, Uq);
    [~, G] = control_update(X, L, par_det, tday, F, C, Uq);
    ratio = zeros(1, 3);
    for c = 1:3
        dU = zeros(size(Uq));  dU(c,:) = 0.01*C.umax(c)*(1 + sin((1:nd)/50));
        h = 1e-3;
        fd = (forward_daily(S_det, par_det, tday, F, C, Uq + h*dU) ...
            - forward_daily(S_det, par_det, tday, F, C, Uq - h*dU)) / (2*h);
        ratio(c) = (sum(sum(G .* dU)) / 7) / fd;
    end
    fprintf('\nCost x%d: adjoint gradient / finite difference = %.4f %.4f %.4f (should be close to 1)\n', ...
            mult, ratio);

    % forward-backward sweep, from the quarterly strategy and from no control
    [U1, J1, i1] = fbs(Uq, S_det, par_det, tday, F, C, 500, 1e-3);
    [U2, J2, i2] = fbs(zeros(3, nd), S_det, par_det, tday, F, C, 500, 1e-3);
    if J2 < J1, U = U2;  Jf = J2;  ib = i2;  else, U = U1;  Jf = J1;  ib = i1; end
    fprintf('  sweep from the quarterly strategy: J = %.5g (%s, %d iterations)\n', J1, i1.stop, i1.iter);
    fprintf('  sweep from no control:             J = %.5g (%s, %d iterations)\n', J2, i2.stop, i2.iter);
    fprintf('  remaining distance from the fixed point: %.3f of the control bound\n', ib.gap);
    if abs(J1 - J2) > 0.01*min(J1, J2)
        fprintf('  WARNING: the two sweeps differ by more than 1%%; the problem may have several local optima.\n');
    end
    [~, ~, of] = forward_daily(S_det, par_det, tday, F, C, U);
    loss = 100*(Jq - Jf)/Jf;
    fprintf('  J quarterly = %.5g, J unrestricted = %.5g: the quarterly restriction costs %.1f%%\n', ...
            Jq, Jf, loss);
    lev_f = 100*mean(U, 2) ./ C.umax;
    lev_q = 100*mean(Uq, 2) ./ C.umax;
    fprintf('  mean level (%% of maximum), u1 u2 u3: unrestricted %.1f %.1f %.1f; quarterly %.1f %.1f %.1f\n', ...
            lev_f, lev_q);
    row = [mult, Jq, Jf, loss, oq.burden, of.burden, oq.ccost, of.ccost, ...
           sum(oq.cases)/5, sum(of.cases)/5, lev_q', lev_f'];

    if EVAL_STOCH
        % both strategies on the 2000 epidemics of Table 7 (seed 99)
        [Jsq, cq] = policy_cost(TH(:,1), S_eval, par, H, F, C, 99);
        [Jsf, cf] = policy_cost_daily(U, S_eval, par, H, F, C, 99);
        fprintf('  stochastic evaluation: E[J] %.4g vs %.4g, CVaR0.9 %.4g vs %.4g (quarterly vs unrestricted)\n', ...
                mean(Jsq), mean(Jsf), cvar(Jsq, 0.9), cvar(Jsf, 0.9));
        row = [row, mean(Jsq), mean(Jsf), cvar(Jsq, 0.9), cvar(Jsf, 0.9), ...
               mean(sum(cq,1))/5, mean(sum(cf,1))/5, mean(any(cq > 1e5, 1)), mean(any(cf > 1e5, 1))]; %#ok<AGROW>
    else
        row = [row, nan(1, 8)]; %#ok<AGROW>
    end
    rows = [rows; row]; %#ok<AGROW>
    CTRL = [CTRL; repmat(mult, nd, 1), (1:nd)', tday', U', Uq']; %#ok<AGROW>
end

vn = {'cost_mult','J_quarterly','J_unrestricted','loss_pct','burden_quarterly','burden_unrestricted', ...
      'control_cost_quarterly','control_cost_unrestricted','cases_per_year_quarterly','cases_per_year_unrestricted', ...
      'u1_pct_quarterly','u2_pct_quarterly','u3_pct_quarterly','u1_pct_unrestricted','u2_pct_unrestricted','u3_pct_unrestricted', ...
      'EJ_quarterly','EJ_unrestricted','CVaR90_quarterly','CVaR90_unrestricted', ...
      'stoch_cases_per_year_quarterly','stoch_cases_per_year_unrestricted','P100k_quarterly','P100k_unrestricted'};
writetable(array2table(rows, 'VariableNames', vn), 'fbs_summary.csv');
writetable(array2table(CTRL, 'VariableNames', {'cost_mult','day','t_weeks', ...
    'u1','u2','u3','u1_quarterly','u2_quarterly','u3_quarterly'}), 'fbs_controls.csv');
fbs_figure(CTRL, C, 'Fig_fbs.pdf');
fprintf('\nSaved fbs_summary.csv, fbs_controls.csv and Fig_fbs.pdf\n');
end   % of main function

function fbs_figure(CTRL, C, fname)
    % weekly unrestricted controls (lines) and quarterly strategy (steps)
    % over the whole horizon 2024-2028, as percentages of the maximum
    fig = figure('Units', 'centimeters', 'Position', [2 2 18 15], 'Color', 'w', 'Visible', 'off');
    ttl = {'Personal protection', 'Habitat reduction', 'Adult control'};
    mults = [1 3 10];  col = [0.16 0.44 0.69; 0.84 0.38 0.20; 0.30 0.30 0.30];
    for c = 1:3
        subplot(3, 1, c);  hold on;
        for m = 1:3
            R = CTRL(CTRL(:,1) == mults(m), :);
            yr = 2024 + (R(:,2) - 1)/365.25;
            plot(yr, 100*R(:,3+c)/C.umax(c), '-', 'Color', col(m,:), 'LineWidth', 1.3);
            plot(yr, 100*R(:,6+c)/C.umax(c), ':', 'Color', col(m,:), 'LineWidth', 1.1);
        end
        xlim([2024 2029]);  grid on;  box on;
        set(gca, 'XTick', 2024:2029);
        ylabel('% of maximum');
        title(sprintf('(%s) %s', char('A' + c - 1), ttl{c}), 'HorizontalAlignment', 'left');
        if c == 1
            legend({'x1 unrestricted','x1 quarterly','x3 unrestricted','x3 quarterly', ...
                    'x10 unrestricted','x10 quarterly'}, 'Location', 'northeast', 'Box', 'off', ...
                    'FontSize', 7, 'NumColumns', 3);
        end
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
%% =====================================================================
%  Forward-backward sweep for the deterministic control problem (24)
%% =====================================================================
function [J, X, out] = forward_daily(S0, par, tday, F, C, U)
    % Deterministic model (Z = 1) on the daily grid with daily controls
    % U (3 x nd), using the semi-implicit step of advance_ctrl. Returns the
    % cost J of (24), the state at the start of each day (12 x nd+1) and
    % its parts (burden, control cost, reported cases per day).
    nd = size(U, 2);  dt = 1/7;  Ty = 365.25/7;
    mu = F.mu; p2 = F.g+mu; p3 = F.th+mu; p4 = F.psi+mu; p5 = F.vphi+mu; p7 = F.rho+mu;
    Khab = par(1);  piD = par(2);
    a1 = par(3)*cos(par(4));  b1 = par(3)*sin(par(4));
    x = S0(1:12);  X = zeros(12, nd+1);  X(:,1) = x;
    burden = 0;  ccost = 0;  cases = zeros(1, nd);
    for k = 1:nd
        u = U(:,k);  t = tday(k);
        sn=x(1); sh=x(2); e=x(3); iha=x(4); ihs=x(5); h=x(6);
        r1=x(7); r2=x(8); ad=x(9); sd=x(10); ed=x(11); idd=x(12);
        mut = F.muD + u(3);  q = F.epsD + mut;
        phi = (1 - u(1)) * F.phiD*(1 + a1*cos(2*pi*t/Ty) + b1*sin(2*pi*t/Ty));
        lH  = phi*F.bH*idd;
        lD  = phi*F.bD*(F.eta*iha + ihs);
        ndv = sd + ed + idd;
        Q   = F.th*iha + (1-F.sig)*F.psi*ihs + F.vphi*h;
        cases(k) = F.prep*F.N*(1-F.xi)*F.g*e*dt;
        burden = burden + (C.A(1)*ihs + C.A(2)*h)*dt;
        ccost  = ccost + 0.5*sum(C.B .* u.^2)*dt;
        sn2  = (sn + mu*dt) / (1 + (lH + mu)*dt);
        sh2  = (sh + F.rho*r1*dt) / (1 + (F.chi*lH + mu)*dt);
        e2   = (e + lH*(sn + F.chi*sh)*dt) / (1 + p2*dt);
        iha2 = (iha + F.xi*F.g*e*dt) / (1 + p3*dt);
        ihs2 = (ihs + (1-F.xi)*F.g*e*dt) / (1 + p4*dt);
        h2   = (h + F.sig*F.psi*ihs*dt) / (1 + p5*dt);
        r12  = (r1 + (1-piD)*Q*dt) / (1 + p7*dt);
        r22  = (r2 + piD*Q*dt) / (1 + mu*dt);
        ad2  = (ad + F.tau*ndv*dt) / (1 + (F.alpha + F.muA*(1 + (1 + u(2))*ad/Khab))*dt);
        sd2  = (sd + F.alpha*ad*dt) / (1 + (lD + mut)*dt);
        ed2  = (ed + lD*sd*dt) / (1 + q*dt);
        id2  = (idd + F.epsD*ed*dt) / (1 + mut*dt);
        tot  = sn2 + sh2 + e2 + iha2 + ihs2 + h2 + r12 + r22;
        x = [[sn2; sh2; e2; iha2; ihs2; h2; r12; r22]/tot; ad2; sd2; ed2; id2];
        X(:,k+1) = x;
    end
    J = burden + ccost;
    out.burden = burden;  out.ccost = ccost;  out.cases = cases;
end

function L = backward_daily(X, par, tday, F, C, U)
    % Adjoint system of Supplementary Section S3, integrated backwards from
    % lambda(T) = 0 on the daily grid. Each step treats the diagonal term of
    % lambda_i implicitly (the crowding term makes lambda_9 stiff) and the
    % coupling terms explicitly. L(:,k) is the adjoint at the start of day k.
    nd = size(U, 2);  dt = 1/7;  Ty = 365.25/7;
    mu = F.mu; p2 = F.g+mu; p3 = F.th+mu; p4 = F.psi+mu; p5 = F.vphi+mu; p7 = F.rho+mu;
    Khab = par(1);  piD = par(2);
    a1 = par(3)*cos(par(4));  b1 = par(3)*sin(par(4));
    L = zeros(12, nd+1);  l = zeros(12, 1);
    for k = nd:-1:1
        x = X(:,k);  u = U(:,k);  t = tday(k);
        sn=x(1); sh=x(2); iha=x(4); ihs=x(5); ad=x(9); sd=x(10); idd=x(12);
        ph  = (1 - u(1)) * F.phiD*(1 + a1*cos(2*pi*t/Ty) + b1*sin(2*pi*t/Ty));
        lH  = ph*F.bH*idd;
        lD  = ph*F.bD*(F.eta*iha + ihs);
        mut = F.muD + u(3);
        lR  = (1-piD)*l(7) + piD*l(8);
        dv  = ph*F.bD*sd*(l(11) - l(10));
        % dlambda_i/dt = a_i*lambda_i - b_i  (equation S2)
        a = [lH + mu; F.chi*lH + mu; p2; p3; p4; p5; p7; mu; ...
             F.alpha + F.muA + 2*F.muA*(1 + u(2))*ad/Khab; lD + mut; F.epsD + mut; mut];
        b = [lH*l(3);
             F.chi*lH*l(3);
             F.xi*F.g*l(4) + (1-F.xi)*F.g*l(5);
             F.th*lR + F.eta*dv;
             C.A(1) + F.sig*F.psi*l(6) + (1-F.sig)*F.psi*lR + dv;
             C.A(2) + F.vphi*lR;
             F.rho*l(2);
             0;
             F.alpha*l(10);
             F.tau*l(9) + lD*l(11);
             F.tau*l(9) + F.epsD*l(12);
             F.tau*l(9) - ph*F.bH*(sn*(l(1) - l(3)) + F.chi*sh*(l(2) - l(3)))];
        l = (l + dt*b) ./ (1 + dt*a);
        L(:,k) = l;
    end
end

function [Ustar, G] = control_update(X, L, par, tday, F, C, U)
    % optimality conditions (25): the minimiser of the Hamiltonian over the
    % control box, day by day; G is the gradient of the Hamiltonian in u
    % at the current controls U (used for the gradient check)
    nd = size(L, 2) - 1;  Ty = 365.25/7;
    Khab = par(1);  a1 = par(3)*cos(par(4));  b1 = par(3)*sin(par(4));
    x = X(:, 1:nd);  l = L(:, 1:nd);
    sn=x(1,:); sh=x(2,:); iha=x(4,:); ihs=x(5,:); ad=x(9,:); sd=x(10,:); ed=x(11,:); idd=x(12,:);
    phiD = F.phiD*(1 + a1*cos(2*pi*tday(1:nd)/Ty) + b1*sin(2*pi*tday(1:nd)/Ty));
    s1 = phiD*F.bH.*idd.*(sn.*(l(3,:) - l(1,:)) + F.chi*sh.*(l(3,:) - l(2,:))) ...
       + phiD*F.bD.*(F.eta*iha + ihs).*sd.*(l(11,:) - l(10,:));
    s2 = F.muA*l(9,:).*ad.^2/Khab;
    s3 = l(10,:).*sd + l(11,:).*ed + l(12,:).*idd;
    S  = [s1; s2; s3];
    Ustar = min(repmat(C.umax, 1, nd), max(0, S ./ repmat(C.B, 1, nd)));
    G = repmat(C.B, 1, nd) .* U - S;
end

function [U, J, info] = fbs(U0, S0, par, tday, F, C, maxit, tol)
    % forward-backward sweep with a relaxed update: U <- w*U + (1-w)*U*,
    % where U* minimises the Hamiltonian given the current adjoint. A step
    % is accepted only if it lowers the cost, and the relaxation w is
    % increased (smaller steps) after a rejected step; this makes the sweep
    % monotone, so the result is never worse than its starting point.
    U = U0;  [J, X] = forward_daily(S0, par, tday, F, C, U);
    w = 0.5;  info = struct('J', J, 'converged', false, 'iter', 0);
    umax = repmat(C.umax, 1, size(U,2));
    for it = 1:maxit
        L = backward_daily(X, par, tday, F, C, U);
        Us = control_update(X, L, par, tday, F, C, U);
        if isfield(C, 'block') && C.block > 1
            Us = block_average(Us, C.block);   % controls constant within blocks
        end
        accepted = false;
        while w < 0.999
            Ut = w*U + (1 - w)*Us;
            [Jt, Xt] = forward_daily(S0, par, tday, F, C, Ut);
            if Jt <= J
                accepted = true;  break;
            end
            w = 1 - 0.5*(1 - w);                 % halve the step
        end
        if ~accepted
            info.stop = 'no further decrease of the cost along the sweep direction';
            break;
        end
        change = max(abs(Ut(:) - U(:)) ./ umax(:));
        U = Ut;  J = Jt;  X = Xt;  info.J(end+1) = J;  info.iter = it;
        w = max(0.5, 1 - 1.5*(1 - w));           % lengthen the step again
        % the fixed point: U equals the Hamiltonian minimiser U*
        if max(abs(Us(:) - U(:)) ./ umax(:)) < tol && change < tol
            info.converged = true;  info.stop = 'fixed point reached';  break;
        end
        if numel(info.J) > 6 && (info.J(end-5) - J) < 1e-7*abs(J)
            info.converged = true;  info.stop = 'cost no longer changes';  break;
        end
    end
    if ~isfield(info, 'stop'), info.stop = 'maximum number of iterations'; end
    info.gap = max(abs(Us(:) - U(:)) ./ umax(:));   % distance from the fixed point
end

function Ud = quarterly_to_daily(uq, qday)
    % 12 quarterly levels (u1 Q1..Q4, u2 Q1..Q4, u3 Q1..Q4) -> 3 x nd daily controls
    Ud = [uq(qday)'; uq(4 + qday)'; uq(8 + qday)'];
end

function [J, cases, ccost] = policy_cost_daily(U, S0, par, H, F, C, seed)
    % as policy_cost, for daily controls U (3 x total days): the stochastic
    % model with the same common random numbers (seed) as policy_cost
    rng(seed);
    M = size(S0, 2);  P = repmat(par, 1, M);  S = S0;
    nm = numel(H.ndays);  J = zeros(1, M);  cases = zeros(5, M);  ccost = 0;
    d0 = 0;
    for n = 1:nm
        Un = U(:, d0 + (1:H.ndays(n)));  d0 = d0 + H.ndays(n);
        Cn = zeros(1, M);  Ihs = zeros(1, M);  Hh = zeros(1, M);  t = H.tstart(n);
        for k = 1:H.ndays(n)                     % one day at a time
            [S, c1, i1, h1] = advance_ctrl(S, P, t, 1, F, Un(:,k));
            Cn = Cn + c1;  Ihs = Ihs + i1;  Hh = Hh + h1;  t = t + 1/7;
        end
        cc = 0.5 * sum(C.B .* Un.^2, 1) * ones(H.ndays(n), 1) / 7;
        J = J + C.A(1)*Ihs + C.A(2)*Hh + cc;
        ccost = ccost + cc;
        yrs = ceil(n / 12);
        cases(yrs, :) = cases(yrs, :) + F.prep * Cn;
    end
end

function Ub = block_average(U, b)
    % replace the controls by their means over consecutive blocks of b days
    % (the minimiser of the Hamiltonian over controls that are constant
    % within each block, up to the bounds); removes day-to-day chattering
    % caused by the stiff larval crowding term
    nd = size(U, 2);  Ub = U;
    for k0 = 1:b:nd
        idx = k0:min(k0 + b - 1, nd);
        Ub(:, idx) = repmat(mean(U(:, idx), 2), 1, numel(idx));
    end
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

function R0 = R0_fun(p)
    % basic reproduction number at the mean biting rate (equation for R0)
    mu = p.mu;  mut = p.muD;  q = p.epsD + mut;
    Rv = p.alpha*p.tau/((p.alpha + p.muA)*mut);
    m0 = p.alpha*p.K*(p.alpha + p.muA)/p.muA*(Rv - 1)/mut;
    p2 = p.g + mu;  p3 = p.th + mu;  p4 = p.psi + mu;
    R0 = p.phiD*sqrt(p.bH*p.bD*m0/mut * p.epsD/q * p.g/p2*(p.eta*p.xi/p3 + (1 - p.xi)/p4));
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
