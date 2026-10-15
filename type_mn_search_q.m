%% type_mn_search_q.m
% Imitates the parameter search of Penttila & Royle (1995), Section 2:
% "Sets of Type (m,n) in the Affine and Projective Planes of Order Nine".
%
% INPUT : order q of the projective plane (prompted at run time).
% OUTPUT: all arithmetically feasible parameters (m, n; k1, k2) for sets
%         of type (m,n) in a plane of order q.
%
% Search reduction (all from the paper):
%   * n - m must be a PROPER divisor d of q (d = 1 gives a point or its
%     complement, d = q gives a line or its complement; excluded, p.231).
%     So we loop over d | q and put n = m + d: the pair (m,n) is never
%     searched independently - this shrinks the search enormously.
%   * only m < (q+1)/2 is examined (complementary duality, Lemma 1).
%     In fact Lemma 1 allows the slightly sharper cut m <= q+1-n, which
%     also removes complementary duplicates such as (3,6)/(4,7) at q = 9
%     (both satisfy m < (q+1)/2, but each is the complement of the other).
%   * for each candidate, solve   k^2 - B*k + C = 0,
%       B = q*(n+m-1) + n + m,   C = m*n*(q^2+q+1)
%     and keep it only if
%       (C2) all positive roots are integers, and
%       (C3) rho_m, rho_n, sigma_m, sigma_n (below) are non-negative
%            integers (secant counts through points of K / outside K).

clear;

q = input('Order q of the projective plane: ');

found = 0;
Div=divisors(q); Div(Div==1)=[]; Div(Div==q)=[]; % Remove trivial case
for d = Div              % n - m must divide q  (paper, p.231)
    % for m = 0 : floor((q+1)/2) - 1         % m < (q+1)/2  (Lemma 1 duality)
    for m = 0 : q
        % if m > q + 1 - (m + d), continue; end  % sharper cut: drop complement
        n = m + d;
        if m==0 | n==q+1, continue; end % Remove arcs and their complement.
        if n>q+1 break; end
        [k, rho_m,sg_m,t_m, rho_n,sg_n,t_n, feas] = feasible(q, m, n);
        % [k, feas] = feasible(q,m,n);
        if feas
            [m,n,k; rho_m,sg_m,t_m; rho_n,sg_n,t_n]
            % [m,n,k]
            found = found + 1;
        end
    end
end

if found == 0
    fprintf('(no feasible non-trivial parameters)\n');
end

% =========================== local functions ===========================
function [k, rho_m,sg_m,t_m, rho_n,sg_n,t_n, feas] = feasible(q, m, n)
% function [k,feas] = feasible(q, m, n)
% Integer roots of k^2 - B*k + C = 0 plus the paper's integrality checks.
    rho_m=0;rho_n=0;sg_m=0;sg_n=0;t_m=0;t_n=0;
    B = q*(n + m - 1) + n + m;
    C = m*n*(q^2 + q + 1);
    D = B^2 - 4*C;
    k = []; feas = false;
    if D < 0, return; end
    s = floor(sqrt(D));
    if s*s ~= D || mod(B + s, 2) ~= 0, return; end   % (C2) integral roots
    k = sort([(B - s)/2, (B + s)/2]);
    k = k(k > 0);                                    % drop trivial root 0
    if isempty(k), return; end
    dm = n - m;
    rho_m = (n*(q + 1) - k - q) / dm;   % m-secants through a point of K
    rho_n = (k + q - m*(q + 1)) / dm;   % n-secants through a point of K
    sg_m  = (n*(q + 1) - k) / dm;       % m-secants through a point not in K
    sg_n  = (k - m*(q + 1)) / dm;       % n-secants through a point not in K
    vals = [rho_m rho_n sg_m sg_n];
    if any(vals ~= floor(vals)) || any(vals < 0), return; end   % (C3)
    t_m=(n*(q^2+q+1)-k*(q+1))/(n-m); t_n=(k*(q+1)-m*(q^2+q+1))/(n-m);
    feas = true;
end

function D = divisors(n)
% All positive divisors of n.
    D = n ./ find(mod(n, 1:n) == 0);
end
