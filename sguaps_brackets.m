% sguaps_brackets.m
% Experiment 1: SGUA-PS (Tang-Yang 2026, Algorithm 5.1, real case) on random
% PS tensors, with the certified energy bracket
%   lambda0^2 <= f* <= ||T||_F^2,
% where lambda0 is the certified AHOPM rank-one value and f is the best
% energy observed by SGUA-PS (augmented initialization certifies the lower
% end by construction).  Empirical ratios: min f/lambda0^2, max f/(n^2*lambda0^2),
% max f/||T||_F^2.
% Output: results_sguaps_brackets.txt
clear; clc;
rng(20261106);
fid = fopen('results_sguaps_brackets.txt', 'w');
fprintf(fid, 'SGUA-PS approximation of random PS tensors (rng seed 20261106)\r\n');
fprintf(fid, 'shift s = 1, tol 1e-9, max 200 iters, 20 trials, 3 random restarts\r\n');
fprintf(fid, 'certified bracket: lambda0^2 <= f* <= ||T||_F^2\r\n\r\n');
fprintf(fid, '(n,d)   relerr(mean)  iters(mean)  time(s)   min f/lam0^2  max f/(n^2 lam0^2)  max f/F\r\n');

setE = {4,2; 4,3; 4,4; 4,5; 5,2; 5,3; 5,4};
ntrial = 20;
shift = 1;
for a = 1:size(setE,1)
    n = setE{a,1}; d = setE{a,2};
    rels = zeros(ntrial,1); its = rels; ts = rels;
    rlow = ones(ntrial,1); rhin = zeros(ntrial,1); rF = zeros(ntrial,1);
    for t = 1:ntrial
        T = randps(d, n);
        nT2 = norm(T(:))^2;
        % spectral norm via multi-start PS power method (also gives init pair)
        [lamS, zs, ws] = hopmps(T, d, n, 50, 300, 1e-10);
        sig2 = abs(lamS)^2;
        % SGUA-PS with augmented initialization (contains the rank-one pair)
        [fa, ita, ta] = sguaps(T, d, n, zs, ws, shift, true);
        % SGUA-PS with random initializations (3 restarts)
        fb = -inf; itb = 0; tb = 0;
        for q = 1:3
            U0 = randorth(n, 0); V0 = randorth(n, 0);
            [fq, itq, tq] = sguaps(T, d, n, U0, V0, shift, false);
            if fq > fb
                fb = fq; itb = itq; tb = tq;
            end
        end
        fbest = max(fa, fb);
        rels(t) = sqrt(max(0, 1 - fbest/nT2));
        its(t) = ita + itb;
        ts(t) = ta + tb;
        rlow(t) = fa / sig2;
        rhin(t) = fa / (n^2 * sig2);
        rF(t) = fa / nT2;
    end
    fprintf(fid, '(%d,%d)  %.4f      %.1f      %.2f    %.6f    %.6f       %.6f\r\n', ...
        n, d, mean(rels), mean(its), mean(ts), min(rlow), max(rhin), max(rF));
    fprintf('config (%d,%d) done\n', n, d);
end
fclose(fid);
disp('sguaps_brackets done');

% ------------------------- local functions -------------------------
function T = randps(d, n)
% Random PS tensor of order 2d (Gaussian entries, symmetrized within each
% block of d modes).
M = randn(n^d, n^d);
pr = perms(1:d);
nperm = size(pr, 1);
vv = repmat({1:n}, 1, d);
cc = cell(1, d);
[cc{:}] = ndgrid(vv{:});
Tup = zeros(n^d, d);
for s = 1:d
    Tup(:, s) = cc{s}(:);
end
idx = zeros(n^d, nperm);
for q = 1:nperm
    lin = zeros(n^d, 1);
    for s = 1:d
        lin = lin + (Tup(:, pr(q, s)) - 1) * n^(s-1);
    end
    idx(:, q) = lin + 1;
end
Ms = zeros(n^d, n^d);
for q = 1:nperm
    Ms = Ms + M(idx(:, q), :);
end
Ms = Ms / nperm;
Mss = zeros(n^d, n^d);
for q = 1:nperm
    Mss = Mss + Ms(:, idx(:, q));
end
Mss = Mss / nperm;
T = reshape(Mss, repmat(n, 1, 2*d));
end

function kv = kronv(x, d)
kv = 1;
for s = 1:d
    kv = kron(kv, x);
end
end

function [Q] = randorth(n, cplx)
if cplx
    X = randn(n) + 1i*randn(n);
else
    X = randn(n);
end
[Q, ~] = qr(X);
end

function [lam, z, w] = hopmps(T, d, n, nstart, maxit, tol)
M = reshape(T, [n^d, n^d]);
T1 = reshape(T, [n, n^(2*d-1)]);
Tp = permute(T, [2*d, 1:2*d-1]);
T2 = reshape(Tp, [n, n^(2*d-1)]);
best = NaN; bz = []; bw = [];
for s = 1:nstart
    z = randn(n,1); z = z / norm(z);
    w = randn(n,1); w = w / norm(w);
    lamold = 0;
    for it = 1:maxit
        gz = T1 * kron(kronv(w, d), kronv(z, d-1));
        nz = norm(gz);
        if nz < 1e-14
            break;
        end
        z = gz / nz;
        gw = T2 * kron(kronv(w, d-1), kronv(z, d));
        nw = norm(gw);
        if nw < 1e-14
            break;
        end
        w = gw / nw;
        lam = kronv(z, d)' * M * kronv(w, d);
        if abs(lam - lamold) <= tol * max(1, abs(lamold))
            lamold = lam;
            break;
        end
        lamold = lam;
    end
    if isnan(best) || abs(lamold) > abs(best)
        best = lamold; bz = z; bw = w;
    end
end
lam = best; z = bz; w = bw;
end

function [f, iters, elap] = sguaps(T, d, n, u1, v1, shift, aug)
% Shifted gudeco approximation (real PS tensor T of order 2d).
% aug = true: u1, v1 are the best rank-one vectors and the remaining columns
% are orthonormal completions; aug = false: u1, v1 are the first columns of a
% random orthogonal matrix pair.
t0 = tic;
if aug
    X = [u1, randn(n, n-1)];
    [U, ~] = qr(X);
    if U(:,1)' * u1 < 0
        U(:,1) = -U(:,1);
    end
    Y = [v1, randn(n, n-1)];
    [V, ~] = qr(Y);
    if V(:,1)' * v1 < 0
        V(:,1) = -V(:,1);
    end
else
    U = u1; V = v1;   % here u1, v1 are full random orthogonal matrices
end
M = reshape(T, [n^d, n^d]);
T1 = reshape(T, [n, n^(2*d-1)]);
Tp = permute(T, [2*d, 1:2*d-1]);
T2 = reshape(Tp, [n, n^(2*d-1)]);
UUt = zeros(n^d, n); VVt = zeros(n^d, n);
f = -inf; fbest = -inf; iters = 0;
for it = 1:200
    for i = 1:n
        UUt(:, i) = kronv(U(:,i), d);
        VVt(:, i) = kronv(V(:,i), d);
    end
    lam = UUt' * M * VVt;
    fnew = sum(lam(:).^2);
    if fnew > fbest
        fbest = fnew;
    end
    iters = it;
    if abs(fnew - f) <= 1e-9 * max(1, f)
        f = fnew;
        break;
    end
    f = fnew;
    % update U
    K = zeros(n^(2*d-1), n*n);
    for i = 1:n
        zu = kronv(U(:,i), d-1);
        for j = 1:n
            K(:, (j-1)*n+i) = kron(kronv(V(:,j), d), zu);
        end
    end
    G = T1 * K;
    A = zeros(n, n);
    for i = 1:n
        ai = zeros(n,1);
        for j = 1:n
            k = (j-1)*n + i;
            ai = ai + lam(i,j) * (G(:, k) + sign(lam(i,j)) * shift * U(:,i));
        end
        A(:, i) = ai;
    end
    [P, ~, W] = svd(A, 'econ');
    U = P * W';
    % update V
    K2 = zeros(n^(2*d-1), n*n);
    for j = 1:n
        zw = kronv(V(:,j), d-1);
        for i = 1:n
            K2(:, (i-1)*n+j) = kron(zw, kronv(U(:,i), d));
        end
    end
    H = T2 * K2;
    B = zeros(n, n);
    for j = 1:n
        bj = zeros(n,1);
        for i = 1:n
            k = (i-1)*n + j;
            bj = bj + lam(i,j) * (H(:, k) + sign(lam(i,j)) * shift * V(:,j));
        end
        B(:, j) = bj;
    end
    [P2, ~, W2] = svd(B, 'econ');
    V = P2 * W2';
end
f = fbest;
elap = toc(t0);
end
