% moment_check.m
% Experiment 2: (a) spectrum of the spherical moment operator A on Sym^d,
% assembled exactly from Wick pairings, compared with the closed form
%   lambda_d = d! / prod_{i=0}^{d-1}(n+2i),  mu_j recursion, multiplicities
%   dim H_{d-2j} = C(n+d-2j-1, d-2j) - C(n+d-2j-3, d-2j-2);
% (b) Monte Carlo check of E[f] = n^2 tr(A M A' M') for a random PS tensor;
% (c) closed-form comparison of the average bound with the uniform bound
%   n^-(2d-1) of the ambient best rank-one approximation ratio.
% Output: results_moment_check.txt
clear; clc;
fid = fopen('results_moment_check.txt', 'w');

%% ---------------- (a) spectrum ----------------
fprintf(fid, '=== (a) moment operator spectrum on Sym^d (exact Wick pairings) ===\r\n');
fprintf(fid, '(n,d): dim lambda_d(exact) mu_1(exact) mu_2(exact) mineig(numeric) multiset-relerr\r\n');
cases = [3 2; 4 2; 2 3; 3 3; 3 4; 3 5];
for ci = 1:size(cases,1)
    n = cases(ci,1); d = cases(ci,2);
    A = momentA(n, d);
    B = symbasis(n, d);
    As = full(B'*A*B);
    ev = sort(eig(As));
    lamd = factorial(d)/prod(n + 2*(0:d-1));
    muj = zeros(1, floor(d/2)+1);
    for j = 0:floor(d/2)
        muj(j+1) = lamd;
        for i = 0:j-1
            muj(j+1) = muj(j+1)*(n + 2*(d-1-i))/(2*(i+1));
        end
    end
    predVec = [];
    for j = 0:floor(d/2)
        hj = mybinom(n+d-2*j-1, d-2*j) - mybinom(n+d-2*j-3, d-2*j-2);
        predVec = [predVec, repmat(muj(j+1), 1, hj)]; %#ok<AGROW>
    end
    predVec = sort(predVec);
    relerr = norm(ev(:)-predVec(:))/norm(predVec(:));
    mu1 = muj(2);
    if numel(muj) >= 3, mu2 = muj(3); else, mu2 = NaN; end
    fprintf(fid, '(n=%d,d=%d): dim=%d lambda_d=%.10f mu_1=%.10f mu_2=%.10f mineig=%.10f multiset-relerr=%.2e\r\n', ...
        n, d, numel(ev), lamd, mu1, mu2, ev(1), relerr);
    fprintf('(n=%d,d=%d) done\n', n, d);
end

%% ---------------- (b) Monte Carlo identity ----------------
fprintf(fid, '\r\n=== (b) E[f] = n^2 tr(A M A'' M'') Monte Carlo, (n,d)=(3,2) ===\r\n');
n = 3; d = 2;
rng(20261108);
T0 = randps(d, n);
M = reshape(T0, n^d, n^d);
Aex = momentA(n, d);
exv = n^2*trace(Aex*M*Aex'*M');
Nmc = 4000; fs = zeros(Nmc,1);
for s = 1:Nmc
    [Qu, Ru] = qr(randn(n)); Qu = Qu*diag(sign(diag(Ru)));
    [Qv, Rv] = qr(randn(n)); Qv = Qv*diag(sign(diag(Rv)));
    UoD = zeros(n^d, n); VoD = zeros(n^d, n);
    for j = 1:n
        UoD(:,j) = kronv(Qu(:,j), d);
        VoD(:,j) = kronv(Qv(:,j), d);
    end
    C = UoD'*M*VoD;
    fs(s) = norm(C(:))^2;
end
fprintf(fid, 'exact = %.8f ; MC(%d) = %.8f ; rel err = %.2e\r\n', ...
    exv, Nmc, mean(fs), abs(mean(fs)-exv)/exv);
fprintf('(b) done\n');

%% ---------------- (c) bound comparison ----------------
fprintf(fid, '\r\n=== (c) uniform vs average bound (fractions of ||T||_F^2) ===\r\n');
fprintf(fid, '(n,d)  uniform n^-(2d-1)   average (d!)^2 n^2/prod(n+2i)^2   factor   e(T)<=\r\n');
list = [2 2; 3 2; 4 2; 5 2; 3 3; 4 3; 3 4; 4 4];
for k = 1:size(list,1)
    n = list(k,1); d = list(k,2);
    un = n^-(2*d-1);
    av = (factorial(d)^2 * n^2) / prod(n + 2*(0:d-1))^2;
    fprintf(fid, '(%d,%d)  %.6e   %.6e   %.2f   %.4f\r\n', ...
        n, d, un, av, av/un, sqrt(1-av));
end
fclose(fid);
disp('moment_check done');

%% ---------------- local functions ----------------
function kv = kronv(x, d)
kv = 1;
for s = 1:d
    kv = kron(kv, x);
end
end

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

function A = momentA(n, d)
% exact E[u^{od d} (u^{od d})'] on R^{n^d} via sphere-moment pairings
grids = cell(1, 2*d);
[grids{:}] = ndgrid(1:n);
P = allpairs(1:2*d);
Tens = zeros(repmat(n,1,2*d));
for p = 1:size(P,1)
    Tp = true(repmat(n,1,2*d));
    for r = 1:d
        a = P(p,2*r-1); b = P(p,2*r);
        Tp = Tp & (grids{a} == grids{b});
    end
    Tens = Tens + double(Tp);
end
A = reshape(Tens, n^d, n^d)/prod(n + 2*(0:d-1));
end

function P = allpairs(lst)
if numel(lst) == 0, P = zeros(0,0); return; end
a = lst(1); rest = lst(2:end);
P = [];
for r = 1:numel(rest)
    b = rest(r);
    rest2 = [rest(1:r-1), rest(r+1:end)];
    Sub = allpairs(rest2);
    if isempty(Sub)
        P = [P; a, b]; %#ok<AGROW>
    else
        for s = 1:size(Sub,1)
            P = [P; [a, b, Sub(s,:)]]; %#ok<AGROW>
        end
    end
end
end

function B = symbasis(n, d)
mis = multisets(n, d);
m = size(mis,1);
B = zeros(n^d, m);
for a = 1:m
    t = zeros(repmat(n,1,d));
    up = unique(perms(mis(a,:)), 'rows');
    for k = 1:size(up,1)
        lin = up(k,1);
        for qq = 2:d, lin = (lin-1)*n + up(k,qq); end
        t(lin) = t(lin) + 1;
    end
    B(:,a) = t(:)/norm(t(:));
end
end

function C = multisets(n, d)
if d == 1, C = (1:n)'; return; end
Prev = multisets(n, d-1);
C = [];
for k = 1:size(Prev,1)
    for v = Prev(k,end):n
        C = [C; Prev(k,:), v]; %#ok<AGROW>
    end
end
end

function c = mybinom(a, b)
if b < 0 || b > a, c = 0; else, c = nchoosek(a, b); end
end
