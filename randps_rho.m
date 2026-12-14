% randps_rho.m
% Random PS tensors: rho^2 = ||T||_sigma^2 / ||T||_F^2 versus the average
% bound c_{n,d}, with a high-restart AHOPM spectral estimator (which returns
% certified LOWER bounds of ||T||_sigma, hence of rho^2). Purpose: provide
% the paper's own sampling evidence for the Corollary 3.6 statement that on
% random PS tensors the spectral bound is typically the sharper one
% (rho^2 > c_{n,d}), and that inf rho^2 < 1/n^2 (e.g. at (4,3)).
% Output: results_randps_rho.txt
clear; clc;
fid = fopen('results_randps_rho.txt', 'w');
fprintf(fid, 'Random PS tensors: rho^2 = ||T||_sigma^2/||T||_F^2 vs average bound c_{n,d}\r\n');
fprintf(fid, 'High-restart AHOPM (500 starts, tol 1e-10): certified lower bounds of rho^2\r\n\r\n');

cfgs = [2 2; 3 2; 4 2; 3 3; 4 3];
nsamp = 3;
nstart = 500; maxit = 800; tol = 1e-10;
rng(20261109);
for k = 1:size(cfgs,1)
    n = cfgs(k,1); d = cfgs(k,2);
    c = (factorial(d)^2 * n^2) / prod(n + 2*(0:d-1))^2;
    rv = zeros(nsamp,1);
    for s = 1:nsamp
        T = randps(d, n);
        lam = hopmrand(T, 2*d, n, nstart, maxit, tol);
        rv(s) = abs(lam)^2 / sum(T(:).^2);
        fprintf('(%d,%d) sample %d/%d: rho^2_lb = %.4f (c=%.4f)\n', ...
            n, d, s, nsamp, rv(s), c);
    end
    fprintf(fid, '(n=%d,d=%d): c=%.4f ; rho^2_lb mean=%.4f min=%.4f max=%.4f ; mean/c=%.2f\r\n', ...
        n, d, c, mean(rv), min(rv), max(rv), mean(rv)/c);
end
fclose(fid);
disp('randps_rho done');

%% ---------------- local functions ----------------
function T = randps(d, n)
M = randn(n^d, n^d);
pr = perms(1:d);
nperm = size(pr,1);
vv = repmat({1:n},1,d);
cc = cell(1,d);
[cc{:}] = ndgrid(vv{:});
Tup = zeros(n^d, d);
for s = 1:d
    Tup(:,s) = cc{s}(:);
end
idx = zeros(n^d, nperm);
for q = 1:nperm
    lin = zeros(n^d,1);
    for s = 1:d
        lin = lin + (Tup(:,pr(q,s))-1)*n^(s-1);
    end
    idx(:,q) = lin + 1;
end
Ms = zeros(n^d,n^d);
for q = 1:nperm
    Ms = Ms + M(idx(:,q), :);
end
Ms = Ms/nperm;
Mss = zeros(n^d,n^d);
for q = 1:nperm
    Mss = Mss + Ms(:,idx(:,q));
end
Mss = Mss/nperm;
T = reshape(Mss, repmat(n,1,2*d));
end

function lam = hopmrand(T, D, n, nstart, maxit, tol)
best = 0;
for s = 1:nstart
    V = cell(D,1);
    for k = 1:D
        v = randn(n,1); V{k} = v/norm(v);
    end
    lamold = 0;
    for it = 1:maxit
        for k = 1:D
            rest = setdiff(1:D, k);
            Ts = reshape(permute(T,[k rest]), [n n^(D-1)]);
            kv = 1;
            for q = D-1:-1:1
                kv = kron(kv, V{rest(q)});
            end
            g = Ts*kv; ng = norm(g);
            if ng < 1e-14, break; end
            V{k} = g/ng;
        end
        lam = 1;
        for k = D:-1:1
            lam = kron(lam, V{k});
        end
        lam = lam'*T(:);
        if abs(lam - lamold) <= tol*max(1,abs(lamold))
            lamold = lam; break;
        end
        lamold = lam;
    end
    if abs(lamold) > abs(best), best = lamold; end
end
lam = best;
end