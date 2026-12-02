%% Figure style: force a light theme (R2025a+ otherwise follows the OS dark mode)
% Figure style: force a light theme (R2025a+ otherwise follows the OS dark mode)
clear; close all;
figopts = {'Color','w'};
if ~isMATLABReleaseOlderThan('R2025a'), figopts = [figopts, {'Theme','light'}]; end

%% Section 4.3: 4-sensor example ----
% ---- Section 4.3: 4-sensor example ----
rng(3);
N = 4; Tlen = 300; nu = 100; jfault = 3; h = 5;
mu    = [20; 21; 19.5; 20.5];     % healthy means (e.g. degrees C)
sigma = [1; 1; 1; 1];             % noise std of each sensor
delta = 1*sigma;                  % fault size we design for (1 std)

X = mu + sigma.*randn(N, Tlen);                       % N x T data matrix
X(jfault, nu+1:end) = X(jfault, nu+1:end) + delta(jfault);

L = (delta./sigma.^2).*(X - mu) - delta.^2./(2*sigma.^2);   % N x T local LLRs
W = zeros(N, Tlen); w = zeros(N,1);
for t = 1:Tlen
    w = max(0, w + L(:,t));       % all local CUSUMs updated at once
    W(:,t) = w;
end
G = max(W, [], 1);                % global max statistic
Talarm = find(G >= h, 1);
[~, jhat] = max(W(:, Talarm));
fprintf('Fault in sensor %d after t = %d | alarm at T = %d (delay %d) | isolated sensor j-hat = %d\n', ...
        jfault, nu, Talarm, Talarm - nu, jhat);

tshow = [50 100 Talarm-6 Talarm-3 Talarm];
disp(array2table(round(W(:, tshow), 2), 'VariableNames', compose('t_%d', tshow), ...
                 'RowNames', compose('W_%d', (1:N)')));

figure(figopts{:},'Position',[100 100 950 750]);
tiledlayout(3,1,'TileSpacing','compact');
nexttile; plot(X','.-'); xline(nu,'r--','fault'); ylabel('X_{i,t}');
legend(compose('sensor %d', 1:N),'Location','eastoutside'); title('Raw readings (the fault is hard to spot by eye)');
nexttile; plot(W','LineWidth',1.3); hold on; yline(h,'k--','h'); xline(nu,'r--'); xline(Talarm,'m-','alarm');
ylim([0 3*h]); ylabel('W_{i,t}'); legend(compose('W_%d', 1:N),'Location','eastoutside');
title(sprintf('Local CUSUMs: sensor %d climbs, the others stay near 0', jfault));
nexttile; imagesc(W); colorbar; yticks(1:N); ylabel('sensor'); xlabel('t'); clim([0 h]);
hold on; xline(nu,'r--'); xline(Talarm,'m-');
title('Heat map of W_{i,t} (colour saturated at h)');

%% Section 4.4: calibrated thresholds, delay and isolation accuracy vs N ----
% ---- Section 4.4: calibrated thresholds, delay and isolation accuracy vs N ----
rng(5);
d = 1;                                                        % standardised sensors, 1-sigma fault
sieg = @(Dl, b) (exp(-2*Dl.*b) + 2*Dl.*b - 1)./(2*Dl.^2);   % Siegmund's approximation (Part 1)
A    = @(h) sieg(-d/2, h/d + 1.166);                          % single-sensor ARL0
ADD1 = @(h) sieg(+d/2, h/d + 1.166);                          % single-sensor delay
gamma = 1000; nu = 50; R = 2000; Nlist = [1 2 4 8 16 32];
out = zeros(numel(Nlist), 8);
for q = 1:numel(Nlist)
    N  = Nlist(q);
    hN = fzero(@(h) log(A(h)) - log(N*gamma), [0.1 40]);
    W = zeros(R, N); Tst = zeros(R,1); jh = zeros(R,1); active = true(R,1); t = 0;
    while any(active)
        t = t + 1; idx = find(active);
        Z = randn(numel(idx), N);
        if t > nu, Z(:,1) = Z(:,1) + d; end            % fault on sensor 1 after nu
        W(idx,:) = max(0, W(idx,:) + d*Z - d^2/2);
        [G, jarg] = max(W(idx,:), [], 2);
        hit = G >= hN;
        Tst(idx(hit)) = t; jh(idx(hit)) = jarg(hit); active(idx(hit)) = false;
    end
    ok   = Tst > nu;                                     % no false alarm before the fault
    dly  = Tst(ok) - nu;
    pIso = mean(jh(ok) == 1);
    pIsoTh = 1 - (N-1)/N * ADD1(hN)/gamma;               % theory from Section 4.2
    out(q,:) = [N, hN, hN - log(N), mean(~ok), mean(dly), ADD1(hN), (log(gamma)+log(N))/(d^2/2), pIso];
    fprintf('N=%2d  isolation: MC %.3f   theory %.3f\n', N, pIso, pIsoTh);
end
disp(array2table(out, 'VariableNames', {'N','h_N','h_N_minus_logN','P_FA_before_nu', ...
     'ADD_MC','ADD_Siegmund_at_hN','first_order','isolation_acc'}));

figure(figopts{:},'Position',[100 100 900 340]);
tiledlayout(1,2,'TileSpacing','compact');
nexttile; semilogx(out(:,1), out(:,5),'ko','MarkerFaceColor','k'); hold on;
semilogx(out(:,1), out(:,6),'b-','LineWidth',1.4); semilogx(out(:,1), out(:,7),'r--');
xlabel('number of sensors N'); ylabel('ADD (samples)'); grid on;
legend('Monte Carlo','single-sensor CUSUM delay at h_N','(log\gamma + log N)/D','Location','northwest');
title('Delay grows only like log N');
nexttile; semilogx(out(:,1), out(:,8),'ko-','MarkerFaceColor','k'); ylim([0.9 1.001]); grid on;
xlabel('number of sensors N'); ylabel('P(correct isolation)'); title('Isolation accuracy (\gamma = 1000)');

%% Section 4.5: ROC curves (ADD vs. PFA) and ADD vs. SNR of the max rule for several N ----
% ---- Section 4.5: ROC curves (ADD vs. PFA) and ADD vs. SNR of the max rule for several N ----
rng(9);
R = 2000; nu = 1000; Tpost = 300; Tt = nu + Tpost;                % trials; fault after nu (10^3 pre-change samples, as in [Kataria 2026]); post-change horizon
snrdB = -6:2:6;  i0 = find(snrdB == 0);                            % SNR = 10 log10(delta^2/sigma^2); left panel at 0 dB (delta = sigma)
pfaT = [0.01 0.02 0.05 0.1 0.2 0.3 0.4 0.5 0.6 0.7 0.8 0.9 0.95];  % target PFAs: one threshold (one marker) each
pfa0 = 0.05;  k0 = find(pfaT == pfa0);                             % operating point of the ADD-vs-SNR panel
NlistR = [1 4 16 64];                                              % numbers of sensors; the fault hits sensor 1
mnames = compose('max rule, N = %d', NlistR);
nM = numel(mnames);
PFA = zeros(numel(pfaT), nM, numel(snrdB)); ADD = PFA; CENS = PFA;
for q = 1:numel(snrdB)
    d = 10^(snrdB(q)/20);                                          % true delta/sigma
    Mx = zeros(R, Tt, nM, 'single');
    for r = 1:nM                                                   % one simulation per N (local CUSUMs tuned to the true delta)
        N = NlistR(r); W = zeros(R, N); Mrun = -inf(R, 1);
        for t = 1:Tt
            Z = randn(R, N);
            if t > nu, Z(:, 1) = Z(:, 1) + d; end
            W = max(0, W + d*Z - d^2/2);
            Mrun = max(Mrun, max(W, [], 2));
            Mx(:, t, r) = Mrun;
        end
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


vn = {'N_1', 'N_4', 'N_16', 'N_64'};
disp('ADD vs. PFA at SNR = 0 dB (rows: thresholds):');
disp(array2table([pfaT' squeeze(ADD(:, :, i0))], 'VariableNames', [{'PFA'}, vn]));
disp(sprintf('ADD vs. SNR at PFA = %.2f:', pfa0));
disp(array2table([snrdB' squeeze(ADD(k0, :, :))'], 'VariableNames', [{'SNR_dB'}, vn]));
if any(CENS(:)), fprintf('Some runs had no alarm within %d post-change samples (max fraction %.3f); their delay is counted as %d.\n', Tpost, max(CENS(:)), Tpost); end

%% New part: start from a clean workspace (keep only the figure style)
% New part: start from a clean workspace (keep only the figure style)
clearvars -except figopts;

%% Section 5.1: visual example, N = 10 sensors, m = 3 affected ----
% ---- Section 5.1: visual example, N = 10 sensors, m = 3 affected ----
rng(31);
N = 10; m = 3; d = 1; Tlen = 250; nu = 100; p0 = 0.1;
mixf = @(Wm) sum(log(1 - p0 + p0*exp(Wm)), 1);       % mixture statistic (column-wise over sensors)

Z = randn(N, Tlen);
Z(1:m, nu+1:end) = Z(1:m, nu+1:end) + d;            % sensors 1..m get a 1-sigma bias
L = d*Z - d^2/2;                                    % standardised local LLRs
W = zeros(N, Tlen); w = zeros(N,1);
for t = 1:Tlen, w = max(0, w + L(:,t)); W(:,t) = w; end
Gmax = max(W,[],1); Gsum = sum(W,1); Gmix = mixf(W);

fprintf('Healthy-period averages (t <= %d): mean W_i = %.2f, mean Gsum = %.2f (noise floor ~ N*E[W]), mean Gmix = %.2f\n', ...
        nu, mean(W(:,1:nu),'all'), mean(Gsum(1:nu)), mean(Gmix(1:nu)));

figure(figopts{:},'Position',[100 100 950 600]);
tiledlayout(2,1,'TileSpacing','compact');
nexttile; plot(W(m+1:end,:)','Color',[.7 .7 .7]); hold on; plot(W(1:m,:)','LineWidth',1.5);
xline(nu,'r--','fault'); ylim([0 15]); ylabel('W_{i,t}');
title(sprintf('Local CUSUMs: %d affected sensors (colour) and %d healthy ones (grey)', m, N-m));
nexttile; plot(Gmax,'LineWidth',1.4); hold on; plot(Gsum,'LineWidth',1.4); plot(Gmix,'LineWidth',1.4);
xline(nu,'r--'); ylim([0 40]); xlabel('t'); ylabel('global statistic');
legend('max','sum','mixture (p_0 = 0.1)','Location','northwest');
title('Sum and mixture grow ~m times faster after the fault; the sum also has a noise floor before it');

%% Section 5.2: Monte Carlo threshold calibration under H_inf ----
% ---- Section 5.2: Monte Carlo threshold calibration under H_inf ----
rng(32);
gamma = 1000; R = 2000; Tmax = 15000;
grids = {3:0.25:10, 4:0.5:30, 0.5:0.25:10};          % max, sum, mixture
names = {'max','sum','mixture'};
Tc = cell(1,3);
for r = 1:3, Tc{r} = nan(R, numel(grids{r})); end

W = zeros(R, N); active = true(R,1); t = 0;
while any(active) && t < Tmax
    t = t + 1; idx = find(active);
    W(idx,:) = max(0, W(idx,:) + d*randn(numel(idx), N) - d^2/2);   % rows: paths, cols: sensors
    Gs = {max(W(idx,:),[],2), sum(W(idx,:),2), sum(log(1 - p0 + p0*exp(W(idx,:))),2)};
    done = true(numel(idx),1);
    for r = 1:3
        cr = (Gs{r} >= grids{r}) & isnan(Tc{r}(idx,:));
        [rr, cc] = find(cr);
        Tc{r}(sub2ind(size(Tc{r}), idx(rr), cc)) = t;
        done = done & ~isnan(Tc{r}(idx,end));
    end
    active(idx(done)) = false;
end

hstar = zeros(1,3);
figure(figopts{:});
for r = 1:3
    valid = all(~isnan(Tc{r}), 1);                  % thresholds reached by every path
    arl = mean(Tc{r}(:, valid));
    hstar(r) = interp1(log(arl), grids{r}(valid), log(gamma));
    semilogy(grids{r}(valid), arl, 'o-', 'LineWidth', 1.2); hold on;
    fprintf('%-8s threshold for ARL0 = %d :  h = %.3f\n', names{r}, gamma, hstar(r));
end
yline(gamma,'k--','\gamma'); legend(names,'Location','southeast'); grid on;
xlabel('threshold'); ylabel('ARL_0 (Monte Carlo)'); title(sprintf('Calibration, N = %d sensors', N));

%% Section 5.3: delay vs m with calibrated thresholds ----
% ---- Section 5.3: delay vs m with calibrated thresholds ----
rng(33);
nu = 100; R = 2000; mlist = [1 2 3 5 7 10];
ADD = zeros(numel(mlist), 3); PFA = zeros(numel(mlist), 3);
for q = 1:numel(mlist)
    mm = mlist(q);
    W = zeros(R, N); Tst = zeros(R, 3); active = true(R,1); t = 0;
    while any(active)
        t = t + 1; idx = find(active);
        Z = randn(numel(idx), N);
        if t > nu, Z(:,1:mm) = Z(:,1:mm) + d; end
        W(idx,:) = max(0, W(idx,:) + d*Z - d^2/2);
        Gs = [max(W(idx,:),[],2), sum(W(idx,:),2), sum(log(1 - p0 + p0*exp(W(idx,:))),2)];
        for r = 1:3
            hit = Gs(:,r) >= hstar(r) & Tst(idx,r) == 0;
            Tst(idx(hit), r) = t;
        end
        active(idx(all(Tst(idx,:) > 0, 2))) = false;
    end
    for r = 1:3
        ok = Tst(:,r) > nu;
        ADD(q,r) = mean(Tst(ok,r) - nu);
        PFA(q,r) = mean(~ok);
    end
end
D = d^2/2;
disp(array2table([mlist' ADD log(gamma)./(mlist'*D)], 'VariableNames', ...
     {'m_affected','ADD_max','ADD_sum','ADD_mixture','lower_bound_logGamma_over_mD'}));

figure(figopts{:});
plot(mlist, ADD, 'o-', 'LineWidth', 1.5); hold on;
plot(mlist, log(gamma)./(mlist*D), 'k--');
xlabel('number of affected sensors m'); ylabel('ADD (samples)'); grid on;
legend([names, {'first-order bound log\gamma / (mD)'}], 'Location','northeast');
title(sprintf('Delay at equal ARL_0 = %d, N = %d', gamma, N));

%% Section 5.4: ROC curves (ADD vs. PFA) and ADD vs. SNR of the max, sum and mixture rules ----
% ---- Section 5.4: ROC curves (ADD vs. PFA) and ADD vs. SNR of the max, sum and mixture rules ----
rng(34);
R = 2000; nu = 1000; Tpost = 300; Tt = nu + Tpost;                % trials; fault after nu (10^3 pre-change samples, as in [Kataria 2026]); post-change horizon
snrdB = -6:2:6;  i0 = find(snrdB == 0);                            % SNR = 10 log10(delta^2/sigma^2); left panel at 0 dB (delta = sigma)
pfaT = [0.01 0.02 0.05 0.1 0.2 0.3 0.4 0.5 0.6 0.7 0.8 0.9 0.95];  % target PFAs: one threshold (one marker) each
pfa0 = 0.05;  k0 = find(pfaT == pfa0);                             % operating point of the ADD-vs-SNR panel
N = 10; mR = 3; p0 = 0.1;                                          % sensors, affected sensors (1..mR), mixture weight
mnames = {'max', 'sum', sprintf('mixture (p_0 = %g)', p0)};
nM = numel(mnames);
PFA = zeros(numel(pfaT), nM, numel(snrdB)); ADD = PFA; CENS = PFA;
for q = 1:numel(snrdB)
    d = 10^(snrdB(q)/20);                                          % true delta/sigma
    Mx = zeros(R, Tt, nM, 'single');
    W = zeros(R, N); Mrun = -inf(R, nM);
    for t = 1:Tt
        Z = randn(R, N);
        if t > nu, Z(:, 1:mR) = Z(:, 1:mR) + d; end
        W = max(0, W + d*Z - d^2/2);                               % local CUSUMs tuned to the true delta
        Mrun = max(Mrun, [max(W, [], 2), sum(W, 2), sum(log(1 - p0 + p0*exp(W)), 2)]);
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


vn = {'max', 'sum', 'mixture'};
disp('ADD vs. PFA at SNR = 0 dB (rows: thresholds):');
disp(array2table([pfaT' squeeze(ADD(:, :, i0))], 'VariableNames', [{'PFA'}, vn]));
disp(sprintf('ADD vs. SNR at PFA = %.2f:', pfa0));
disp(array2table([snrdB' squeeze(ADD(k0, :, :))'], 'VariableNames', [{'SNR_dB'}, vn]));
if any(CENS(:)), fprintf('Some runs had no alarm within %d post-change samples (max fraction %.3f); their delay is counted as %d.\n', Tpost, max(CENS(:)), Tpost); end

%% New part: start from a clean workspace (keep only the figure style)
% New part: start from a clean workspace (keep only the figure style)
clearvars -except figopts;

%% Sections 6.1-6.3: fault types, kernel set-up, kernel-matrix picture ----
% ---- Sections 6.1-6.3: fault types, kernel set-up, kernel-matrix picture ----
rng(51);
% fault generators (all standardised: healthy = N(0,1))
a = 0.95; s_b = sqrt(1 - a^2);                          % bimodal: mean 0, variance a^2 + s_b^2 = 1
gen.healthy  = @(sz) randn(sz);
gen.mean     = @(sz) randn(sz) + 1;                     % bias fault (+1 sigma)
gen.variance = @(sz) 2*randn(sz);                       % noise doubles, same mean
gen.bimodal  = @(sz) a*sign(rand(sz) - 0.5) + s_b*randn(sz);   % same mean AND variance
ftypes = {'mean','variance','bimodal'};

% reference pool (healthy training data) and median-heuristic bandwidth
M  = 2000; Y = gen.healthy([M 1]);
Dm = abs(Y - Y.'); bw = median(Dm(triu(true(M),1)));   % median pairwise distance
kfun = @(u, v) exp(-(u - v).^2/(2*bw^2));
Kyy = kfun(Y, Y.'); cyy = (sum(Kyy,'all') - M)/(M*(M-1));
xg  = linspace(-10, 10, 4001)';                        % grid for the embedding mu_P(z)
muY = mean(kfun(xg, Y.'), 2);
embY = @(x) interp1(xg, muY, x, 'linear', 0);
fprintf('Bandwidth (median heuristic) = %.3f,  c_yy = %.4f\n', bw, cyy);

% large-sample MMD^2 of each fault vs healthy (the "signal" each detector must find)
n = 3000; fprintf('%-9s  mean   var    MMD^2\n', 'fault');
mmd2v = zeros(1, numel(ftypes));
for f = 1:numel(ftypes)
    xq = gen.(ftypes{f})([n 1]);
    Kxx = kfun(xq, xq.'); mmd2v(f) = (sum(Kxx,'all') - n)/(n*(n-1)) - 2*mean(embY(xq)) + cyy;
    fprintf('%-9s %5.2f  %5.2f  %.4f\n', ftypes{f}, mean(xq), var(xq), mmd2v(f));
end

figure(figopts{:},'Position',[100 100 1000 380]);
tiledlayout(1,2,'TileSpacing','compact');
nexttile; hold on; edges = -6:0.2:6;
histogram(gen.healthy([1e5 1]), edges, 'Normalization','pdf', 'DisplayStyle','stairs', 'LineWidth',2, 'EdgeColor','k');
for f = 1:numel(ftypes)
    histogram(gen.(ftypes{f})([1e5 1]), edges, 'Normalization','pdf', 'DisplayStyle','stairs', 'LineWidth',1.3);
end
legend([{'healthy N(0,1)'}, ftypes], 'Location','northwest'); xlabel('x'); ylabel('density');
title('Fault distributions (variance & bimodal keep mean 0)');
nexttile;
% healthy segment, then bimodal segment; sorted within each segment so the structure is visible
% (MMD only uses block averages, so re-ordering samples inside a segment changes nothing)
seq = [sort(gen.healthy([150 1])); sort(gen.bimodal([150 1]))];
Ks = kfun(seq, seq.'); H = 1:150; B = 151:300;
blk = @(I,J) mean(Ks(I,J),'all');
fprintf('Block averages: healthy-healthy %.3f | bimodal-bimodal %.3f | cross %.3f  ->  MMD^2 ~ %.3f\n', ...
        blk(H,H), blk(B,B), blk(H,B), blk(H,H) + blk(B,B) - 2*blk(H,B));
imagesc(Ks); axis square; colorbar; xline(150.5,'r-','LineWidth',1.5); yline(150.5,'r-','LineWidth',1.5);
title('Kernel matrix: healthy | bimodal (sorted within segments)'); xlabel('sample index'); ylabel('sample index');

%% Section 6.4: Monte Carlo calibration (healthy data only) ----
% ---- Section 6.4: Monte Carlo calibration (healthy data only) ----
rng(52);
m = 10; gamma = 1000; R = 1000; Ncal = 4; Tcap = 40000;    % Tcap in samples
d = 0.5*mmd2v(strcmp(ftypes,'bimodal'));               % drift = half the MMD^2 of the smallest fault
fprintf('Drift d = %.4f (half of the bimodal MMD^2)\n', d);
blockstat = @(X) (sum(kfun(reshape(X,[],m,1), reshape(X,[],1,m)), [2 3]) - m)/(m*(m-1)) ...
                 - 2*mean(embY(X), 2) + cyy;           % X: (paths x m) -> (paths x 1)
hK = 0.02:0.01:1.2;  hG = 2:0.25:9;
TK = nan(R, numel(hK)); TG = nan(R, numel(hG));
Wk = zeros(R,1); Wp = zeros(R,1); Wm = zeros(R,1);
for n = 1:Tcap/m
    X = gen.healthy([R m]);
    Wk = max(0, Wk + blockstat(X) - d);
    cr = (Wk >= hK) & isnan(TK);  TK(cr) = n*m;
    for i = 1:m                                         % Gaussian CUSUM runs sample by sample
        Wp = max(0, Wp + X(:,i) - 0.5);  Wm = max(0, Wm - X(:,i) - 0.5);
        cr = (max(Wp,Wm) >= hG) & isnan(TG);  TG(cr) = (n-1)*m + i;
    end
end
vK = all(~isnan(TK),1); vG = all(~isnan(TG),1);
arlK = mean(TK(:,vK)); arlG = mean(TG(:,vG));
hKstar  = interp1(log(arlK), hK(vK), log(gamma));
hGstar  = interp1(log(arlG), hG(vG), log(gamma));
hKstarN = interp1(log(arlK), hK(vK), log(gamma*Ncal));  % for the N-sensor max rule (ARL0 ~ A(h)/N)
fprintf('Kernel CUSUM   : h* = %.3f  (ARL0 = %d samples);  for N = %d sensors: h*_N = %.3f\n', hKstar, gamma, Ncal, hKstarN);
fprintf('Gaussian CUSUM : h* = %.3f  (two-sided, |delta| = 1)\n', hGstar);

%% Section 6.5: delay per fault type ----
% ---- Section 6.5: delay per fault type ----
rng(57);
R = 1000; cap = 20000;
tab = zeros(numel(ftypes), 4);
for f = 1:numel(ftypes)
    g = gen.(ftypes{f});
    Wk = zeros(R,1); Wp = zeros(R,1); Wm = zeros(R,1); TkF = zeros(R,1); TgF = zeros(R,1);
    n = 0;
    while (any(TkF == 0) || any(TgF == 0)) && n*m < cap
        n = n + 1; X = g([R m]);
        Wk = max(0, Wk + blockstat(X) - d);
        TkF(Wk >= hKstar & TkF == 0) = n*m;
        for i = 1:m
            Wp = max(0, Wp + X(:,i) - 0.5); Wm = max(0, Wm - X(:,i) - 0.5);
            TgF(max(Wp,Wm) >= hGstar & TgF == 0) = (n-1)*m + i;
        end
    end
    missK = mean(TkF == 0); missG = mean(TgF == 0);
    TkF(TkF == 0) = cap; TgF(TgF == 0) = cap;
    tab(f,:) = [mean(TkF), mean(TgF), missK, missG];
end
disp(array2table(tab, 'RowNames', ftypes, 'VariableNames', {'ADD_kernel','ADD_gaussian','miss_kernel','miss_gaussian'}));

figure(figopts{:});
b = bar(tab(:,1:2)); set(gca,'YScale','log'); xticklabels(ftypes); grid on;
ylabel('ADD (samples, log scale)'); legend('kernel CUSUM (m = 10)','Gaussian two-sided CUSUM','Location','northwest');
yline(gamma,'k:','ARL_0'); title(sprintf('Detection delay at equal ARL_0 = %d samples', gamma));

%% Section 6.6: ROC curves (ADD vs. PFA) -- kernel vs. Gaussian CUSUM, one panel per fault type ----
% ---- Section 6.6: ROC curves (ADD vs. PFA) -- kernel vs. Gaussian CUSUM, one panel per fault type ----
rng(59);
R = 1000; nu = 1000; Tpost = 3000; Tt = nu + Tpost;               % trials; fault after nu (10^3 pre-change samples, as in [Kataria 2026]); horizon
nbT = Tt/m;                                                        % blocks of m samples
pfaT = [0.01 0.02 0.05 0.1 0.2 0.3 0.4 0.5 0.6 0.7 0.8 0.9 0.95];  % target PFAs: one threshold (one marker) each
mnames = {sprintf('kernel CUSUM (m = %d)', m), 'Gaussian two-sided CUSUM'};
nM = 2; nf = numel(ftypes);
PFA = zeros(numel(pfaT), nM, nf); ADD = PFA; CENS = PFA;
for f = 1:nf
    g = gen.(ftypes{f});
    Mk = zeros(R, nbT, 'single'); Mg = zeros(R, Tt, 'single');      % running maxima: kernel per block, Gaussian per sample
    Wk = zeros(R, 1); Wp = zeros(R, 1); Wm = zeros(R, 1); mk = zeros(R, 1); mg = zeros(R, 1);
    for n = 1:nbT
        if (n-1)*m >= nu, X = g([R m]); else, X = gen.healthy([R m]); end   % nu is a multiple of m
        Wk = max(0, Wk + blockstat(X) - d);  mk = max(mk, Wk);  Mk(:, n) = mk;
        for i = 1:m
            Wp = max(0, Wp + X(:, i) - 0.5);  Wm = max(0, Wm - X(:, i) - 0.5);
            mg = max(mg, max(Wp, Wm));  Mg(:, (n-1)*m + i) = mg;
        end
    end
    for r = 1:nM
        if r == 1, Mr = Mk; tnu = nu/m; tscale = m; else, Mr = Mg; tnu = nu; tscale = 1; end
        s = sort(Mr(:, tnu));
        for k = 1:numel(pfaT)
            h = s(max(1, ceil((1 - pfaT(k))*R)));                  % threshold with P(alarm by nu) ~ pfaT(k)
            T = tscale*(sum(Mr < h, 2) + 1);                       % stopping time in samples (> Tt: no alarm)
            ok = T > nu;
            PFA(k, r, f)  = mean(~ok);
            ADD(k, r, f)  = mean(min(T(ok), Tt) - nu);             % runs without an alarm count as Tt - nu
            CENS(k, r, f) = mean(T(ok) > Tt);
        end
    end
end

figure(figopts{:}, 'Position', [100 100 1250 420]);
tiledlayout(1, nf, 'TileSpacing', 'compact');
mkr = {'^', 's'};  cols = lines(nM);
for f = 1:nf
    nexttile; hold on;
    for r = 1:nM
        plot(PFA(:, r, f), ADD(:, r, f), ['-' mkr{r}], 'Color', cols(r, :), 'MarkerFaceColor', cols(r, :), 'LineWidth', 1.2);
    end
    xlim([0 1]); set(gca, 'YScale', 'log'); grid on; box on;
    xlabel('PFA'); ylabel('ADD (samples, log scale)'); title(sprintf('%s fault', ftypes{f}));
    if f == 1, legend(mnames, 'Location', 'northeast'); end
end
drawnow;

for f = 1:nf
    fprintf('%s fault:\n', ftypes{f});
    disp(array2table([pfaT' ADD(:, :, f) CENS(:, :, f)], 'VariableNames', {'PFA', 'ADD_kernel', 'ADD_gaussian', 'no_alarm_kernel', 'no_alarm_gaussian'}));
end
fprintf('Runs without an alarm within %d post-change samples are counted as %d (a lower bound on their delay).\n', Tpost, Tpost);

% ==================== Part 7: the sensors of a room as one vector ====================
%% Section 7.2: what the multidimensional kernel CUSUM sees -- the two faults at d = 2, signal per block against d, one run of W_n ----
% ---- Section 7.2: what the multidimensional kernel CUSUM sees -- the two faults at d = 2, signal per block against d, one run of W_n ----
clearvars -except figopts;
rng(112);
rho = 0.8; m = 10; Mp = 300; dgrid = [2 4 8 16 32 64];
healthy = @(n, d) sqrt(rho)*randn(n, 1) + sqrt(1 - rho)*randn(n, d);        % same model as Section 7.1
sqd = @(A, B) max(sum(A.^2, 2) + sum(B.^2, 2)' - 2*(A*B'), 0);               % squared distances between rows
gen = {@(n, d) healthy(n, d), @(n, d) randn(n, d), @(n, d) healthy(n, d) + [ones(n, 1), zeros(n, d - 1)]};
gname = {'healthy', 'correlation break', 'one sensor +1 sigma'};
% (1) block statistic Delta = MMD^2 estimate of one block of m vectors against the healthy pool (exactly as in Section 7.3)
nb = 2000;                                                                    % blocks per case
BW = zeros(1, numel(dgrid)); MU = zeros(3, numel(dgrid)); SD = MU;
for k = 1:numel(dgrid)
    d = dgrid(k);
    Y = healthy(Mp, d); D2 = sqd(Y, Y); bw2 = median(D2(triu(true(Mp), 1))); BW(k) = bw2;
    cyy = (sum(exp(-D2/(2*bw2)), 'all') - Mp)/(Mp*(Mp - 1));
    for g = 1:3
        X = gen{g}(nb*m, d);
        cross = reshape(mean(exp(-sqd(X, Y)/(2*bw2)), 2), m, nb);           % (1/M) sum_j k(x_i, y_j) for every vector
        Dl = zeros(nb, 1);
        for b = 1:nb
            Xb = X((b - 1)*m + (1:m), :);
            Dl(b) = (sum(exp(-sqd(Xb, Xb)/(2*bw2)), 'all') - m)/(m*(m - 1)) - 2*mean(cross(:, b)) + cyy;
        end
        MU(g, k) = mean(Dl); SD(g, k) = std(Dl);
    end
end
snr = (MU(2:3, :) - MU(1, :))./SD(1, :);                                     % mean rise of Delta after the fault, in healthy standard deviations
fprintf('Block statistic Delta (m = %d vectors against a pool of M = %d healthy vectors), %d blocks per case\n', m, Mp, nb);
disp(array2table([dgrid' BW' MU' SD(1, :)' snr'], 'VariableNames', ...
    {'d', 'lambda2_median', 'mean_healthy', 'mean_corr_break', 'mean_one_sensor', 'sd_healthy', 'SNR_corr_break', 'SNR_one_sensor'}));
fprintf('lambda^2 / d = %s  (the bandwidth grows like d)\n', mat2str(round(BW./dgrid, 2)));
% (2) one run of the kernel CUSUM at d = 64 for both faults (drift beta = half the MMD^2 of the correlation break, as in Section 7.3)
d = 64; nu = 1000; Tt = 2500; nB = Tt/m;
Y = healthy(Mp, d); D2 = sqd(Y, Y); bw2 = median(D2(triu(true(Mp), 1)));
cyy = (sum(exp(-D2/(2*bw2)), 'all') - Mp)/(Mp*(Mp - 1));
Xf = randn(2000, d); mmdf = (sum(exp(-sqd(Xf, Xf)/(2*bw2)), 'all') - 2000)/(2000*1999) - 2*mean(exp(-sqd(Xf, Y)/(2*bw2)), 'all') + cyy;
beta = 0.5*mmdf;
W = zeros(nB, 2);
for f = 1:2
    X = healthy(Tt, d);
    if f == 1, X(nu+1:end, :) = randn(Tt - nu, d); else, X(nu+1:end, 1) = X(nu+1:end, 1) + 1; end
    w = 0;
    for b = 1:nB
        Xb = X((b - 1)*m + (1:m), :);
        Dl = (sum(exp(-sqd(Xb, Xb)/(2*bw2)), 'all') - m)/(m*(m - 1)) - 2*mean(exp(-sqd(Xb, Y)/(2*bw2)), 'all') + cyy;
        w = max(0, w + Dl - beta); W(b, f) = w;
    end
end
fprintf('d = 64: beta = %.4f; W_n at the end (sample %d): correlation break %.3f, one sensor +1 sigma %.3f\n', beta, Tt, W(end, 1), W(end, 2));
% figure: (a) the two faults at d = 2, (b) signal per block against d, (c) the run of (2)
figure(figopts{:}, 'Position', [100 100 1150 360]);
tiledlayout(1, 3, 'TileSpacing', 'compact');
nexttile; H = healthy(600, 2); B = randn(600, 2);
plot(B(:, 1), B(:, 2), '.', 'Color', [0.85 0.33 0.1]); hold on; plot(H(:, 1), H(:, 2), '.', 'Color', [0.3 0.3 0.3]);
axis equal; xlim([-4 4]); ylim([-4 4]); grid on; xlabel('sensor 1'); ylabel('sensor 2');
legend('correlation break', 'healthy (correlation 0.8)', 'Location', 'southeast', 'FontSize', 7);
title('(a) d = 2: each sensor N(0,1) in both');
nexttile; loglog(dgrid, max(snr', 1e-2), '-o', 'LineWidth', 1.3); yline(1, 'k:'); grid on; xticks(dgrid); xlim([1.8 72]);
xlabel('number of sensors d (log)'); ylabel('rise of \Delta / healthy std (log)');
legend(gname(2:3), 'Location', 'southwest', 'FontSize', 7); title('(b) signal in one block of 10 vectors');
nexttile; plot((1:nB)*m, W, 'LineWidth', 1.3); xline(nu, 'k--', 'fault starts', 'LabelVerticalAlignment', 'middle'); grid on;
xlabel('sample'); ylabel('W_n'); legend(gname(2:3), 'Location', 'northwest', 'FontSize', 7); title('(c) kernel CUSUM, one run, d = 64');
drawnow;

%% Section 7.3: one d-dimensional vector -- per-sensor rules, residual variance, kernel (MMD), multivariate variance and Hotelling CUSUMs, d = 4, 16, 64 ----
% ---- Section 7.3: one d-dimensional vector -- per-sensor rules, residual variance, kernel (MMD), multivariate variance and Hotelling CUSUMs, d = 4, 16, 64 ----
% Healthy: all d sensors watch one room, x = sqrt(rho)*c + sqrt(1 - rho)*e (each sensor N(0,1), pairwise correlation rho).
% Fault 1 (correlation break): after nu the sensors become independent N(0,1) -- every sensor ALONE still looks healthy.
% Fault 2 (sparse shift): sensor 1 shifts by +1 sigma, the other d - 1 stay healthy.
clearvars -except figopts;
rng(111);
dlist = [4 16 64]; rho = 0.8; R = 400; nu = 1000; Tpost = 1500; Tt = nu + Tpost; m = 10; Mp = 300;
pfaT = 0.05; rv = 1.8;                                                         % PFA of the comparison; variance ratio of the residual detector
fnames = {'correlation break', 'one sensor +1 sigma'};
dnames = {'max of per-sensor mean CUSUMs', 'max of residual variance CUSUMs', 'multidimensional kernel CUSUM (MMD)', 'multivariate variance CUSUM (whitened)', 'Hotelling block-mean CUSUM (whitened)'};
nD = numel(dnames);
ADD = nan(nD, numel(dlist), 2); MISS = ADD;                                    % detector x d x fault
healthy = @(n, d) sqrt(rho)*randn(n, 1) + sqrt(1 - rho)*randn(n, d);
sqd = @(A, B) max(sum(A.^2, 2) + sum(B.^2, 2)' - 2*(A*B'), 0);               % squared distances between rows
for id = 1:numel(dlist)
    d = dlist(id);
    Y = healthy(Mp, d); D2 = sqd(Y, Y); bw2 = median(D2(triu(true(Mp), 1)));  % healthy pool and median-heuristic bandwidth
    cyy = (sum(exp(-D2/(2*bw2)), 'all') - Mp)/(Mp*(Mp - 1));
    Xf = randn(2000, d); mmdf = (sum(exp(-sqd(Xf, Xf)/(2*bw2)), 'all') - 2000)/(2000*1999) - 2*mean(exp(-sqd(Xf, Y)/(2*bw2)), 'all') + cyy;
    kd = 0.5*mmdf;                                                             % kernel CUSUM drift: half the MMD^2 of the correlation break (as in Part 6)
    sres = sqrt((1 - rho)*(1 + 1/(d - 1)));                                    % healthy std of x_i minus the mean of the others
    st = rng; Rc = chol(cov(healthy(5000, d))); rng(st);                       % healthy covariance ESTIMATED from 5000 vectors (random state restored); whitening z = x / Rc
    for f = 1:2
        Wp = zeros(R, d); Wm = Wp; Wv = Wp; Wk = zeros(R, 1); Ww = Wk; Wh = Wk; B = zeros(R, m, d); Mrun = -inf(R, nD); Mx = zeros(R, Tt, nD, 'single');
        for t = 1:Tt
            x = healthy(R, d);
            if t > nu
                if f == 1, x = randn(R, d); else, x(:, 1) = x(:, 1) + 1; end
            end
            Wp = max(0, Wp + x - 0.5); Wm = max(0, Wm - x - 0.5);               % two-sided mean CUSUM per sensor (|delta| = 1)
            r = (x - (sum(x, 2) - x)/(d - 1))/sres;                            % residual of each sensor against the mean of the others
            Wv = max(0, Wv - log(rv) + (1 - 1/rv^2)*r.^2/2);                    % variance-increase CUSUM on the residual (as Part 9)
            zw = x/Rc;                                                         % whitened vector: healthy covariance = identity
            Ww = max(0, Ww - d/2*log(rv) + (1 - 1/rv)*sum(zw.^2, 2)/2);         % multivariate variance CUSUM: Gaussian LLR for covariance -> rv x covariance
            k = mod(t - 1, m) + 1; B(:, k, :) = reshape(x, R, 1, d);
            if k == m                                                          % block complete: MMD^2 of the block against the pool
                Xb = reshape(B, R*m, d); win = zeros(R, 1);
                for a = 1:m-1, for b = a+1:m
                    win = win + exp(-sum((squeeze(B(:, a, :)) - squeeze(B(:, b, :))).^2, 2)/(2*bw2));
                end, end
                win = 2*win/(m*(m - 1));
                crs = mean(reshape(mean(exp(-sqd(Xb, Y)/(2*bw2)), 2), R, m), 2);
                Wk = max(0, Wk + win - 2*crs + cyy - kd);
                T2 = m*sum((squeeze(mean(B, 2))/Rc).^2, 2);                     % Hotelling T^2 of the block mean (chi-square, d dof, when healthy)
                Wh = max(0, Wh + (T2 - d)/sqrt(2*d) - 0.5);                      % CUSUM of the standardised T^2, drift 0.5
            end
            Mrun = max(Mrun, [max(max(Wp, Wm), [], 2), max(Wv, [], 2), Wk, Ww, Wh]);
            Mx(:, t, :) = reshape(Mrun, R, 1, nD);
        end
        for q = 1:nD                                                           % harness of Fig. 1 at one PFA
            Mr = Mx(:, :, q); srt = sort(Mr(:, nu)); h = srt(ceil((1 - pfaT)*R));
            T = sum(Mr < h, 2) + 1; ok = T > nu;
            ADD(q, id, f) = mean(min(T(ok), Tt) - nu); MISS(q, id, f) = mean(T(ok) > Tt);
        end
    end
end
for f = 1:2
    fprintf('\n%s: ADD at PFA = %.2f (samples; runs without an alarm in %d samples counted as %d)\n', fnames{f}, pfaT, Tpost, Tpost);
    disp(array2table(round(ADD(:, :, f), 1), 'RowNames', dnames, 'VariableNames', compose('d_%d', dlist)));
    fprintf('fraction of runs with no alarm:\n');
    disp(array2table(round(MISS(:, :, f), 3), 'RowNames', dnames, 'VariableNames', compose('d_%d', dlist)));
end
figure(figopts{:}, 'Position', [100 100 1000 380]);
tiledlayout(1, 2, 'TileSpacing', 'compact');
for f = 1:2
    nexttile; semilogy(dlist, max(ADD(:, :, f), 0.5)', '-o', 'LineWidth', 1.3); yline(Tpost, 'k:', 'horizon'); grid on;
    xticks(dlist); xlabel('number of sensors d'); ylabel('ADD at PFA 0.05 (samples, log)'); title(fnames{f});
    legend(dnames, 'Location', 'best', 'FontSize', 7);
end
drawnow;
