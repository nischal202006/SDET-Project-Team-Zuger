%% Figure style: force a light theme (R2025a+ otherwise follows the OS dark mode)
% Figure style: force a light theme (R2025a+ otherwise follows the OS dark mode)
clear; close all;
figopts = {'Color','w'};
if ~isMATLABReleaseOlderThan('R2025a'), figopts = [figopts, {'Theme','light'}]; end

%% Section 1.3: check the LLR facts numerically ----
% ---- Section 1.3: check the LLR facts numerically ----
rng(1);                                   % reproducibility
mu = 0; sigma = 1; delta = 1;             % healthy mean, noise std, fault size
llr = @(x) (delta/sigma^2)*(x - mu) - delta^2/(2*sigma^2);   % Gaussian LLR (boxed formula)
KL  = delta^2/(2*sigma^2);                % D(f1||f0) = D(f0||f1)

n  = 1e6;
x0 = mu + sigma*randn(n,1);               % healthy samples
x1 = mu + delta + sigma*randn(n,1);       % faulty samples
l0 = llr(x0);  l1 = llr(x1);

Phi = @(z) 0.5*erfc(-z/sqrt(2));          % standard normal CDF (base MATLAB, no toolbox)
fprintf('Theory   : E0[l] = %+.4f   E1[l] = %+.4f   Var[l] = %.4f\n', -KL, KL, delta^2/sigma^2);
fprintf('Empirical: E0[l] = %+.4f   E1[l] = %+.4f   Var0[l] = %.4f\n', mean(l0), mean(l1), var(l0));
% l > 0  <=>  x > mu + delta/2 , so P0(l > 0) = 1 - Phi(delta/(2*sigma))
fprintf('P0(l > 0): empirical %.4f, theory %.4f  -> individual healthy LLRs are often positive!\n', ...
        mean(l0 > 0), 1 - Phi(delta/(2*sigma)));

%% Section 1.5: single faulty stream ----
% ---- Section 1.5: single faulty stream ----
rng(7);
Tlen = 300; nu = 100; h = 5;
mu = 0; sigma = 1; delta = 1;
llr = @(x) (delta/sigma^2)*(x - mu) - delta^2/(2*sigma^2);

x = mu + sigma*randn(1, Tlen);
x(nu+1:end) = x(nu+1:end) + delta;        % bias fault after nu
ell = llr(x);

W = zeros(1, Tlen); Wprev = 0;
for t = 1:Tlen
    W(t) = max(0, Wprev + ell(t));
    Wprev = W(t);
end
Talarm = find(W >= h, 1);
nuhat  = find(W(1:Talarm-1) == 0, 1, 'last');     % last reset before the alarm
if isempty(nuhat), nuhat = 0; end
fprintf('True change after nu = %d | alarm at T = %d | delay = %d samples | estimated change after nu_hat = %d\n', ...
        nu, Talarm, Talarm - nu, nuhat);
fprintf('Theory: slope of W after change ~ KL = %.2f  ->  delay ~ h/KL = %.0f samples\n', delta^2/2/sigma^2, h/(delta^2/2/sigma^2));

figure(figopts{:},'Position',[100 100 900 700]);
tl = tiledlayout(3,1,'TileSpacing','compact');
nexttile; plot(x,'.-'); xline(nu,'r--','fault'); ylabel('X_t'); title('Sensor readings');
nexttile; plot(ell,'.','Color',[.6 .6 .6]); hold on; plot(movmean(ell,25),'b','LineWidth',1.5);
yline(0,'k:'); xline(nu,'r--'); ylabel('{\itl}_t'); legend('{\itl}_t','25-sample running mean','Location','northwest');
title('LLR: running mean moves from -1/2 to +1/2');
nexttile; plot(W,'k','LineWidth',1.5); hold on; yline(h,'r--','h');
xline(nu,'r--'); xline(Talarm,'m-','alarm','LabelHorizontalAlignment','right'); xline(nuhat,'g:','\nu-hat','LabelHorizontalAlignment','left');
ylim([0 3*h]); ylabel('W_t'); xlabel('t'); title('CUSUM statistic (zoomed to 0..3h; it keeps growing after the alarm)');

%% Section 1.6: Monte Carlo ARL0 and delay vs. threshold h (d = delta/sigma = 1) ----
% ---- Section 1.6: Monte Carlo ARL0 and delay vs. threshold h (d = delta/sigma = 1) ----
rng(11);
d = 1;                       % SNR delta/sigma
R = 2000;                    % Monte Carlo paths
hgrid = 1:0.5:6;
H = numel(hgrid);

sieg = @(Dl, b) (exp(-2*Dl.*b) + 2*Dl.*b - 1)./(2*Dl.^2);      % Siegmund ARL approximation
ARL0_th = sieg(-d/2, hgrid/d + 1.166);
ADD_th  = sieg(+d/2, hgrid/d + 1.166);

Tfirst = cell(1,2);          % {1}: no fault (ARL0),  {2}: fault from t = 1 (delay)
for scen = 1:2
    zshift = (scen == 2)*d;                       % standardised mean of the data
    Tc = nan(R, H); W = zeros(R,1); active = true(R,1); t = 0;
    while any(active)
        t = t + 1;
        idx = find(active);
        z = randn(numel(idx),1) + zshift;
        W(idx) = max(0, W(idx) + d*z - d^2/2);    % LLR increment in standardised units
        cr = (W(idx) >= hgrid) & isnan(Tc(idx,:));% which thresholds are crossed for the first time
        [rr, cc] = find(cr);
        Tc(sub2ind([R H], idx(rr), cc)) = t;
        active(idx) = isnan(Tc(idx,end));         % stop a path once the largest h is crossed
    end
    Tfirst{scen} = Tc;
end
ARL0_mc = mean(Tfirst{1});  ADD_mc = mean(Tfirst{2});
se0 = std(Tfirst{1})/sqrt(R);

disp(table(hgrid', round(exp(hgrid))', round(ARL0_th)', round(ARL0_mc)', round(se0)', ...
           (hgrid/(d^2/2))', ADD_th', ADD_mc', ...
     'VariableNames', {'h','exp_h_bound','ARL0_Siegmund','ARL0_MC','MC_stderr','h_over_KL','ADD_Siegmund','ADD_MC'}));

figure(figopts{:},'Position',[100 100 1100 360]);
tiledlayout(1,3,'TileSpacing','compact');
nexttile; semilogy(hgrid, ARL0_mc,'ko','MarkerFaceColor','k'); hold on;
semilogy(hgrid, ARL0_th,'b-','LineWidth',1.5); semilogy(hgrid, exp(hgrid),'r--','LineWidth',1.2);
xlabel('threshold h'); ylabel('ARL_0 (samples)'); legend('Monte Carlo','Siegmund','Lorden bound e^h','Location','northwest');
title('False alarms');
nexttile; plot(hgrid, ADD_mc,'ko','MarkerFaceColor','k'); hold on;
plot(hgrid, ADD_th,'b-','LineWidth',1.5); plot(hgrid, hgrid/(d^2/2),'r--','LineWidth',1.2);
xlabel('threshold h'); ylabel('ADD (samples)'); legend('Monte Carlo','Siegmund','h / KL','Location','northwest');
title('Detection delay');
nexttile; semilogx(ARL0_mc, ADD_mc,'ko','MarkerFaceColor','k'); hold on;
semilogx(ARL0_th, ADD_th,'b-','LineWidth',1.5);
semilogx(ARL0_th, log(ARL0_th)/(d^2/2),'r--','LineWidth',1.2);
xlabel('ARL_0 (log scale)'); ylabel('ADD'); legend('CUSUM (MC)','Siegmund','first-order log(ARL_0)/KL','Location','northwest');
title('Trade-off: delay grows like log ARL_0');

%% Section 1.8: ROC curves (ADD vs. PFA) and ADD vs. SNR ----
% ---- Section 1.8: ROC curves (ADD vs. PFA) and ADD vs. SNR ----
rng(13);
R = 2000; nu = 1000; Tpost = 300; Tt = nu + Tpost;                % trials; fault after nu (10^3 pre-change samples, as in [Kataria 2026]); post-change horizon
snrdB = -6:2:6;  i0 = find(snrdB == 0);                            % SNR = 10 log10(delta^2/sigma^2); left panel at 0 dB (delta = sigma)
pfaT = [0.01 0.02 0.05 0.1 0.2 0.3 0.4 0.5 0.6 0.7 0.8 0.9 0.95];  % target PFAs: one threshold (one marker) each
pfa0 = 0.05;  k0 = find(pfaT == pfa0);                             % operating point of the ADD-vs-SNR panel
mnames = {'CUSUM (\delta known, exact LLR)', 'two-sided CUSUM (|\delta| known)'};
nM = numel(mnames);
PFA = zeros(numel(pfaT), nM, numel(snrdB)); ADD = PFA; CENS = PFA;
for q = 1:numel(snrdB)
    d = 10^(snrdB(q)/20);                                          % delta/sigma
    Mx = zeros(R, Tt, nM, 'single');                               % running maximum of each statistic
    Wp = zeros(R, 1); Wm = zeros(R, 1); Mrun = -inf(R, nM);
    for t = 1:Tt
        z = randn(R, 1) + (t > nu)*d;                              % standardised readings
        Wp = max(0, Wp + d*z - d^2/2);  Wm = max(0, Wm - d*z - d^2/2);
        Mrun = max(Mrun, [Wp, max(Wp, Wm)]);
        Mx(:, t, :) = reshape(Mrun, R, 1, nM);
    end
    for r = 1:nM                                                   % sweep the threshold
        Mr = Mx(:, :, r);  s = sort(Mr(:, nu));
        for k = 1:numel(pfaT)
            h = s(max(1, ceil((1 - pfaT(k))*R)));                  % threshold with P(alarm by nu) ~ pfaT(k)
            T = sum(Mr < h, 2) + 1;                                % stopping time (Tt+1 = no alarm)
            ok = T > nu;                                           % no false alarm
            PFA(k, r, q)  = mean(~ok);
            ADD(k, r, q)  = mean(min(T(ok), Tt) - nu);             % runs without an alarm count as Tt - nu
            CENS(k, r, q) = mean(T(ok) > Tt);
        end
    end
end

figure(figopts{:}, 'Position', [100 100 1100 430]);
tiledlayout(1, 2, 'TileSpacing', 'compact');
mk = {'o', 's', '^', 'd', 'p', 'v'};  cols = lines(nM);
nexttile; hold on;
for r = 1:nM
    plot(PFA(:, r, i0), ADD(:, r, i0), ['-' mk{r}], 'Color', cols(r, :), 'MarkerFaceColor', cols(r, :), 'LineWidth', 1.2);
end
xlim([0 1]); ylim([0 1.1*max(max(ADD(:, :, i0)))]); grid on; box on;
xlabel('PFA'); ylabel('ADD (samples)'); legend(mnames, 'Location', 'northeast');
title(sprintf('ADD vs. PFA, SNR = 0 dB, change after \\nu = %d', nu));
nexttile; hold on;
for r = 1:nM
    plot(snrdB, squeeze(ADD(k0, r, :)), ['-' mk{r}], 'Color', cols(r, :), 'MarkerFaceColor', cols(r, :), 'LineWidth', 1.2);
end
grid on; box on; xlabel('SNR = 10 log_{10}(\delta^2/\sigma^2) (dB)'); ylabel('ADD (samples)');
legend(mnames, 'Location', 'northeast'); title(sprintf('ADD vs. SNR at PFA = %.2f', pfa0));
drawnow;

disp(array2table([pfaT' squeeze(PFA(:, :, i0)) squeeze(ADD(:, :, i0))], 'VariableNames', ...
     {'PFA_target', 'PFA_CUSUM', 'PFA_two_sided', 'ADD_CUSUM', 'ADD_two_sided'}));
disp(array2table([snrdB' squeeze(ADD(k0, :, :))'], 'VariableNames', {'SNR_dB', 'ADD_CUSUM', 'ADD_two_sided'}));
if any(CENS(:)), fprintf('Some runs had no alarm within %d post-change samples (max fraction %.3f); their delay is counted as %d.\n', Tpost, max(CENS(:)), Tpost); end

%% New part: start from a clean workspace (keep only the figure style)
% New part: start from a clean workspace (keep only the figure style)
clearvars -except figopts;

%% Section 2.4: all four detectors at equal ARL0 (mu = 0, sigma = 1, fault = 1 sigma) ----
% ---- Section 2.4: all four detectors at equal ARL0 (mu = 0, sigma = 1, fault = 1 sigma) ----
rng(67);
d = 1; w = 200; Nb = 5; lam = 0.1;
gammas = [50 100 200 500 1000];
names  = {'Shewhart (N = 5)', 'EWMA (\lambda = 0.1)', 'CUSUM (|\delta| = 1, known)', 'GLR (w = 200)'};
grids  = {1.5:0.05:3.1, 0.3:0.01:0.8, 1:0.1:7.5, 2:0.1:8.5};      % kappa | EWMA limit | CUSUM h | GLR b
nM = numel(grids);

% (a) calibration under H_inf: first-passage time of every threshold on every grid, in one simulation
R = 500; Tcap = 12000;
Tc = cellfun(@(gr) nan(R, numel(gr)), grids, 'UniformOutput', false);
S = zeros(R, Tcap+1); ge = zeros(R, 1); Wp = zeros(R, 1); Wm = zeros(R, 1); bs = zeros(R, 1);
active = true(R, 1); t = 0;
while any(active) && t < Tcap
    t = t + 1; idx = find(active); xx = randn(numel(idx), 1);
    st = cell(1, nM);
    bs(idx) = bs(idx) + xx;                                        % Shewhart batch sum
    if mod(t, Nb) == 0, st{1} = abs(bs(idx))/sqrt(Nb); bs(idx) = 0; else, st{1} = -inf(numel(idx), 1); end
    ge(idx) = (1 - lam)*ge(idx) + lam*xx;                  st{2} = abs(ge(idx));
    Wp(idx) = max(0, Wp(idx) + d*xx - d^2/2);  Wm(idx) = max(0, Wm(idx) - d*xx - d^2/2);  st{3} = max(Wp(idx), Wm(idx));
    S(idx, t+1) = S(idx, t) + xx;  ks = max(0, t-w):(t-1);
    st{4} = max((S(idx, t+1) - S(idx, ks+1)).^2 ./ (2*(t - ks)), [], 2);
    done = true(numel(idx), 1);
    for r = 1:nM
        cr = (st{r} >= grids{r}) & isnan(Tc{r}(idx, :));
        [rr, cc] = find(cr);
        Tc{r}(sub2ind(size(Tc{r}), idx(rr), cc)) = t;
        done = done & ~isnan(Tc{r}(idx, end));
    end
    active(idx(done)) = false;
end
thr = zeros(nM, numel(gammas));
for r = 1:nM
    v = all(~isnan(Tc{r}), 1);                                     % thresholds reached by every path
    [la, iu] = unique(log(mean(Tc{r}(:, v))));
    gv = grids{r}(v);
    thr(r, :) = interp1(la, gv(iu), log(gammas));
end

% (b) delays: fault of 1 sigma present from t = 1, each detector at its calibrated thresholds
rng(68);
R1 = 1000; Tcap1 = 600;
TF = repmat({zeros(R1, numel(gammas))}, 1, nM);
S = zeros(R1, Tcap1+1); ge = zeros(R1, 1); Wp = zeros(R1, 1); Wm = zeros(R1, 1); bs = zeros(R1, 1);
active = true(R1, 1); t = 0;
while any(active) && t < Tcap1
    t = t + 1; idx = find(active); xx = randn(numel(idx), 1) + d;
    st = cell(1, nM);
    bs(idx) = bs(idx) + xx;
    if mod(t, Nb) == 0, st{1} = abs(bs(idx))/sqrt(Nb); bs(idx) = 0; else, st{1} = -inf(numel(idx), 1); end
    ge(idx) = (1 - lam)*ge(idx) + lam*xx;                  st{2} = abs(ge(idx));
    Wp(idx) = max(0, Wp(idx) + d*xx - d^2/2);  Wm(idx) = max(0, Wm(idx) - d*xx - d^2/2);  st{3} = max(Wp(idx), Wm(idx));
    S(idx, t+1) = S(idx, t) + xx;  ks = max(0, t-w):(t-1);
    st{4} = max((S(idx, t+1) - S(idx, ks+1)).^2 ./ (2*(t - ks)), [], 2);
    done = true(numel(idx), 1);
    for r = 1:nM
        hit = (st{r} >= thr(r, :)) & TF{r}(idx, :) == 0;
        [rr, cc] = find(hit);
        TF{r}(sub2ind(size(TF{r}), idx(rr), cc)) = t;
        done = done & all(TF{r}(idx, :) > 0, 2);
    end
    active(idx(done)) = false;
end
ADD = zeros(nM, numel(gammas)); miss = zeros(1, nM);
for r = 1:nM
    miss(r) = nnz(TF{r} == 0);
    Tr = TF{r}; Tr(Tr == 0) = Tcap1; ADD(r, :) = mean(Tr, 1);
end

disp('Calibrated thresholds:');
disp(array2table([gammas' thr'], 'VariableNames', {'ARL0_target', 'Shewhart_kappa', 'EWMA_limit', 'CUSUM_h', 'GLR_b'}));
disp('Average detection delay (samples), fault of 1 sigma from t = 1:');
disp(array2table([gammas' ADD'], 'VariableNames', {'ARL0', 'Shewhart', 'EWMA', 'CUSUM', 'GLR'}));
if any(miss), fprintf('Runs not detected within %d samples (counted as %d): %s\n', Tcap1, Tcap1, mat2str(miss)); end
fprintf('EWMA limit at ARL0 = 1000 corresponds to L = %.2f\n', thr(2, end)/sqrt(lam/(2 - lam)));

figure(figopts{:}, 'Position', [100 100 820 480]);
cols = lines(nM);
for r = 1:nM
    semilogx(gammas, ADD(r, :), 'o-', 'Color', cols(r, :), 'MarkerFaceColor', cols(r, :), 'LineWidth', 1.6); hold on;
end
semilogx(gammas, log(gammas)/(d^2/2), 'k--', 'LineWidth', 1);
xticks(gammas); grid on;
xlabel('ARL_0 (samples, log scale)'); ylabel('ADD (samples)');
legend([names, {'first-order log(ARL_0)/D (Part 1)'}], 'Location', 'northwest');
title('Plot 1: delay vs false-alarm time, all detectors at equal ARL_0 (1\sigma fault from t = 1)');

%% Section 2.5: ROC curves (ADD vs. PFA) and ADD vs. SNR for every baseline detector ----
% ---- Section 2.5: ROC curves (ADD vs. PFA) and ADD vs. SNR for every baseline detector ----
rng(69);
R = 1000; nu = 1000; Tpost = 300; Tt = nu + Tpost;                % trials; fault after nu (10^3 pre-change samples, as in [Kataria 2026]); post-change horizon
snrdB = -6:2:6;  i0 = find(snrdB == 0);                            % SNR = 10 log10(delta^2/sigma^2); left panel at 0 dB (delta = sigma)
pfaT = [0.01 0.02 0.05 0.1 0.2 0.3 0.4 0.5 0.6 0.7 0.8 0.9 0.95];  % target PFAs: one threshold (one marker) each
pfa0 = 0.05;  k0 = find(pfaT == pfa0);                             % operating point of the ADD-vs-SNR panel
Nb = 5; lam = 0.1; w = 200; p = 10; eta = 2; d0 = 1;               % detector settings of Sections 2.1-2.3 (all designed for a 1-sigma fault)
mnames = {'Shewhart (N = 5)', 'EWMA (\lambda = 0.1)', 'CUSUM (|\delta_0| = 1)', 'GLR (w = 200)', sprintf('filtered derivative (p = %d, \\eta = %d)', p, eta)};
nM = numel(mnames);
PFA = zeros(numel(pfaT), nM, numel(snrdB)); ADD = PFA; CENS = PFA;
for q = 1:numel(snrdB)
    d = 10^(snrdB(q)/20);                                          % true delta/sigma
    Mx = zeros(R, Tt, nM, 'single');                               % running maximum of each statistic
    S = zeros(R, Tt+1); ge = zeros(R, 1); Wp = zeros(R, 1); Wm = zeros(R, 1); bs = zeros(R, 1);
    Dh = -inf(R, 2*p); Mrun = -inf(R, nM);                         % Dh: last 2p filtered-derivative values
    for t = 1:Tt
        xx = randn(R, 1) + (t > nu)*d;
        st = -inf(R, nM);
        bs = bs + xx;                                              % Shewhart: only batch ends can alarm
        if mod(t, Nb) == 0, st(:, 1) = abs(bs)/sqrt(Nb); bs(:) = 0; end
        ge = (1 - lam)*ge + lam*xx;                    st(:, 2) = abs(ge);
        Wp = max(0, Wp + d0*xx - d0^2/2);  Wm = max(0, Wm - d0*xx - d0^2/2);  st(:, 3) = max(Wp, Wm);
        S(:, t+1) = S(:, t) + xx;  ks = max(0, t-w):(t-1);
        st(:, 4) = max((S(:, t+1) - S(:, ks+1)).^2 ./ (2*(t - ks)), [], 2);
        if t >= 2*p                                                % mean of the last p minus mean of the p before
            Dh = [Dh(:, 2:end), (S(:, t+1) - 2*S(:, t-p+1) + S(:, t-2*p+1))/p];
        end
        Ds = sort(Dh, 2, 'descend');  st(:, 5) = Ds(:, eta);        % alarm <=> at least eta crossings in the last 2p samples
        Mrun = max(Mrun, st);
        Mx(:, t, :) = reshape(Mrun, R, 1, nM);
    end
    for r = 1:nM                                                   % sweep the threshold
        Mr = Mx(:, :, r);  s = sort(Mr(:, nu));
        for k = 1:numel(pfaT)
            h = s(max(1, ceil((1 - pfaT(k))*R)));                  % threshold with P(alarm by nu) ~ pfaT(k)
            T = sum(Mr < h, 2) + 1;                                % stopping time (Tt+1 = no alarm)
            ok = T > nu;                                           % no false alarm
            PFA(k, r, q)  = mean(~ok);
            ADD(k, r, q)  = mean(min(T(ok), Tt) - nu);             % runs without an alarm count as Tt - nu
            CENS(k, r, q) = mean(T(ok) > Tt);
        end
    end
end

figure(figopts{:}, 'Position', [100 100 1100 430]);
tiledlayout(1, 2, 'TileSpacing', 'compact');
mk = {'o', 's', '^', 'd', 'p', 'v'};  cols = lines(nM);
nexttile; hold on;
for r = 1:nM
    plot(PFA(:, r, i0), ADD(:, r, i0), ['-' mk{r}], 'Color', cols(r, :), 'MarkerFaceColor', cols(r, :), 'LineWidth', 1.2);
end
xlim([0 1]); set(gca, 'YScale', 'log'); grid on; box on;
xlabel('PFA'); ylabel('ADD (samples, log scale)'); legend(mnames, 'Location', 'northeast');
title(sprintf('ADD vs. PFA, SNR = 0 dB, change after \\nu = %d', nu));
nexttile; hold on;
for r = 1:nM
    plot(snrdB, squeeze(ADD(k0, r, :)), ['-' mk{r}], 'Color', cols(r, :), 'MarkerFaceColor', cols(r, :), 'LineWidth', 1.2);
end
set(gca, 'YScale', 'log'); grid on; box on; xlabel('SNR = 10 log_{10}(\delta^2/\sigma^2) (dB)'); ylabel('ADD (samples, log scale)');
legend(mnames, 'Location', 'northeast'); title(sprintf('ADD vs. SNR at PFA = %.2f', pfa0));
drawnow;


vn = {'Shewhart', 'EWMA', 'CUSUM', 'GLR', 'filtered_derivative'};
disp('ADD vs. PFA at SNR = 0 dB (rows: thresholds):');
disp(array2table([pfaT' squeeze(ADD(:, :, i0))], 'VariableNames', [{'PFA'}, vn]));
disp(sprintf('ADD vs. SNR at PFA = %.2f:', pfa0));
disp(array2table([snrdB' squeeze(ADD(k0, :, :))'], 'VariableNames', [{'SNR_dB'}, vn]));
if any(CENS(:)), fprintf('Some runs had no alarm within %d post-change samples (max fraction %.3f); their delay is counted as %d.\n', Tpost, max(CENS(:)), Tpost); end

%% New part: start from a clean workspace (keep only the figure style)
% New part: start from a clean workspace (keep only the figure style)
clearvars -except figopts;

%% Section 3.3: Monte Carlo calibration under H_inf (sigma = 1, mu = 0) ----
% ---- Section 3.3: Monte Carlo calibration under H_inf (sigma = 1, mu = 0) ----
rng(41);
gamma = 500; R = 500; w = 200; Tcap = 6000; sigma = 1;
bgrid  = 3:0.25:10;                 % GLR thresholds
d0list = [0.5 1 2];                 % CUSUM tuning values delta_0
hgrid  = 0.5:0.25:9;                % CUSUM thresholds

S   = zeros(R, Tcap+1);             % S(:, t+1) = S_t
Wc  = zeros(R, numel(d0list));
TcG = nan(R, numel(bgrid));
TcC = repmat({nan(R, numel(hgrid))}, 1, numel(d0list));
for t = 1:Tcap
    x = sigma*randn(R,1);                          % healthy residuals
    S(:,t+1) = S(:,t) + x;
    ks  = max(0, t-w):(t-1);                       % candidate change points
    num = S(:,t+1) - S(:, ks+1);                   % R x numel(ks)
    Lam = max(num.^2 ./ (2*sigma^2*(t - ks)), [], 2);
    cr = (Lam >= bgrid) & isnan(TcG);  TcG(cr) = t;
    for c = 1:numel(d0list)
        d0 = d0list(c);
        Wc(:,c) = max(0, Wc(:,c) + (d0/sigma^2)*x - d0^2/(2*sigma^2));
        cr = (Wc(:,c) >= hgrid) & isnan(TcC{c});  TcC{c}(cr) = t;
    end
end

% interpolate log(ARL0) vs threshold at gamma, using thresholds crossed by every path
calib = @(Tc, grid) interp1(log(mean(Tc(:, all(~isnan(Tc),1)))), grid(all(~isnan(Tc),1)), log(gamma));
bstar = calib(TcG, bgrid);
hstar = arrayfun(@(c) calib(TcC{c}, hgrid), 1:numel(d0list));
fprintf('GLR threshold b* = %.3f   (ARL0 = %d, window w = %d)\n', bstar, gamma, w);
for c = 1:numel(d0list)
    fprintf('CUSUM tuned to delta0 = %.1f : h* = %.3f\n', d0list(c), hstar(c));
end

%% Section 3.4: delay vs true delta at equal ARL0 ----
% ---- Section 3.4: delay vs true delta at equal ARL0 ----
rng(45);
R = 500; Tcap2 = 3000;
dlist = [0.5 0.75 1 1.5 2 3];
sieg = @(Dl, b) (exp(-2*Dl.*b) + 2*Dl.*b - 1)./(2*Dl.^2);
nd = numel(d0list);
ADD = nan(numel(dlist), 1+nd); MISS = zeros(numel(dlist), 1+nd); oracle = zeros(numel(dlist),1);
for q = 1:numel(dlist)
    dt = dlist(q);
    S = zeros(R, Tcap2+1); Wc = zeros(R, nd); Tst = zeros(R, 1+nd); active = true(R,1); t = 0;
    while any(active) && t < Tcap2
        t = t + 1; idx = find(active);
        x = sigma*randn(numel(idx),1) + dt;              % faulty from t = 1
        S(idx,t+1) = S(idx,t) + x;
        ks  = max(0, t-w):(t-1);
        Lam = max((S(idx,t+1) - S(idx,ks+1)).^2 ./ (2*sigma^2*(t - ks)), [], 2);
        hit = Lam >= bstar & Tst(idx,1) == 0;  Tst(idx(hit),1) = t;
        for c = 1:nd
            d0 = d0list(c);
            Wc(idx,c) = max(0, Wc(idx,c) + (d0/sigma^2)*x - d0^2/(2*sigma^2));
            hit = Wc(idx,c) >= hstar(c) & Tst(idx,1+c) == 0;  Tst(idx(hit),1+c) = t;
        end
        active(idx(all(Tst(idx,:) > 0, 2))) = false;
    end
    MISS(q,:) = mean(Tst == 0);
    Tst(Tst == 0) = Tcap2;                                % censored -> lower bound
    ADD(q,:) = mean(Tst);
    ho = fzero(@(h) log(sieg(-dt/2, h/dt + 1.166)) - log(gamma), [1e-3 50]);
    oracle(q) = sieg(dt/2, ho/dt + 1.166);
end
cn = [{'GLR'}, compose('CUSUM_d0_%g', d0list)];
disp(array2table([dlist' oracle ADD], 'VariableNames', [{'true_delta','oracle_CUSUM'}, cn]));
if any(MISS(:))
    disp('Fraction of runs not detected within the cap (their delay is counted as the cap):');
    disp(array2table([dlist' MISS], 'VariableNames', [{'true_delta'}, cn]));
else
    fprintf('All runs detected within %d samples.\n', Tcap2);
end
fprintf('Worst-case ratio to the oracle over this delta range: GLR %.2f | %s\n', max(ADD(:,1)./oracle), ...
        strjoin(compose('CUSUM d0=%g: %.2f', d0list(:), reshape(max(ADD(:,2:end)./oracle, [], 1), [], 1)), ' | '));

figure(figopts{:});
loglog(dlist, oracle, 'k--', 'LineWidth', 1.5); hold on;
loglog(dlist, ADD(:,1), 'ko-', 'MarkerFaceColor','k', 'LineWidth', 1.5);
for c = 1:nd, loglog(dlist, ADD(:,1+c), 'o-', 'LineWidth', 1.2); end
xlabel('true fault size \delta/\sigma'); ylabel('ADD (samples, log scale)'); grid on;
legend([{'oracle CUSUM (true \delta)','GLR'}, compose('CUSUM \\delta_0 = %.1f', d0list)], 'Location','northeast');
title(sprintf('Delay at equal ARL_0 = %d (capped at %d)', gamma, Tcap2));

%% Section 3.5: ROC curves (ADD vs. PFA) and ADD vs. SNR -- GLR vs. tuned CUSUMs ----
% ---- Section 3.5: ROC curves (ADD vs. PFA) and ADD vs. SNR -- GLR vs. tuned CUSUMs ----
rng(49);
R = 1000; nu = 1000; Tpost = 500; Tt = nu + Tpost;                % trials; fault after nu (10^3 pre-change samples, as in [Kataria 2026]); post-change horizon
snrdB = -6:2:6;  i0 = find(snrdB == 0);                            % SNR = 10 log10(delta^2/sigma^2); left panel at 0 dB (delta = sigma)
pfaT = [0.01 0.02 0.05 0.1 0.2 0.3 0.4 0.5 0.6 0.7 0.8 0.9 0.95];  % target PFAs: one threshold (one marker) each
pfa0 = 0.05;  k0 = find(pfaT == pfa0);                             % operating point of the ADD-vs-SNR panel
w = 200; nd = numel(d0list);                                       % GLR window; CUSUMs tuned to d0list (Section 3.3)
mnames = [{'GLR (w = 200)'}, compose('CUSUM \\delta_0 = %g', d0list)];
nM = numel(mnames);
PFA = zeros(numel(pfaT), nM, numel(snrdB)); ADD = PFA; CENS = PFA;
for q = 1:numel(snrdB)
    d = 10^(snrdB(q)/20);                                          % true delta/sigma
    Mx = zeros(R, Tt, nM, 'single');
    S = zeros(R, Tt+1); Wc = zeros(R, nd); Mrun = -inf(R, nM);
    for t = 1:Tt
        x = randn(R, 1) + (t > nu)*d;
        S(:, t+1) = S(:, t) + x;  ks = max(0, t-w):(t-1);
        Lam = max((S(:, t+1) - S(:, ks+1)).^2 ./ (2*(t - ks)), [], 2);
        Wc = max(0, Wc + d0list.*x - d0list.^2/2);                 % all tuned CUSUMs at once (sigma = 1)
        Mrun = max(Mrun, [Lam, Wc]);
        Mx(:, t, :) = reshape(Mrun, R, 1, nM);
    end
    for r = 1:nM                                                   % sweep the threshold
        Mr = Mx(:, :, r);  s = sort(Mr(:, nu));
        for k = 1:numel(pfaT)
            h = s(max(1, ceil((1 - pfaT(k))*R)));                  % threshold with P(alarm by nu) ~ pfaT(k)
            T = sum(Mr < h, 2) + 1;                                % stopping time (Tt+1 = no alarm)
            ok = T > nu;                                           % no false alarm
            PFA(k, r, q)  = mean(~ok);
            ADD(k, r, q)  = mean(min(T(ok), Tt) - nu);             % runs without an alarm count as Tt - nu
            CENS(k, r, q) = mean(T(ok) > Tt);
        end
    end
end

figure(figopts{:}, 'Position', [100 100 1100 430]);
tiledlayout(1, 2, 'TileSpacing', 'compact');
mk = {'o', 's', '^', 'd', 'p', 'v'};  cols = lines(nM);
nexttile; hold on;
for r = 1:nM
    plot(PFA(:, r, i0), ADD(:, r, i0), ['-' mk{r}], 'Color', cols(r, :), 'MarkerFaceColor', cols(r, :), 'LineWidth', 1.2);
end
xlim([0 1]); ylim([0 1.1*max(max(ADD(:, :, i0)))]); grid on; box on;
xlabel('PFA'); ylabel('ADD (samples)'); legend(mnames, 'Location', 'northeast');
title(sprintf('ADD vs. PFA, SNR = 0 dB, change after \\nu = %d', nu));
nexttile; hold on;
for r = 1:nM
    plot(snrdB, squeeze(ADD(k0, r, :)), ['-' mk{r}], 'Color', cols(r, :), 'MarkerFaceColor', cols(r, :), 'LineWidth', 1.2);
end
set(gca, 'YScale', 'log'); grid on; box on; xlabel('SNR = 10 log_{10}(\delta^2/\sigma^2) (dB)'); ylabel('ADD (samples, log scale)');
legend(mnames, 'Location', 'northeast'); title(sprintf('ADD vs. SNR at PFA = %.2f', pfa0));
drawnow;


vn = {'GLR', 'CUSUM_d0_0p5', 'CUSUM_d0_1', 'CUSUM_d0_2'};
disp('ADD vs. PFA at SNR = 0 dB (rows: thresholds):');
disp(array2table([pfaT' squeeze(ADD(:, :, i0))], 'VariableNames', [{'PFA'}, vn]));
disp(sprintf('ADD vs. SNR at PFA = %.2f:', pfa0));
disp(array2table([snrdB' squeeze(ADD(k0, :, :))'], 'VariableNames', [{'SNR_dB'}, vn]));
if any(CENS(:)), fprintf('Some runs had no alarm within %d post-change samples (max fraction %.3f); their delay is counted as %d.\n', Tpost, max(CENS(:)), Tpost); end

