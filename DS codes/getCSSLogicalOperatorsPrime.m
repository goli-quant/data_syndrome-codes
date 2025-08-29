function [logical_X, logical_Z] = getCSSLogicalOperatorsPrime(C1, C2, p)
% Inputs:
%   C1, C2 - Generator matrices of C1 and C2 over F_p (integers mod p)
%   p - Prime number for field F_p
% Assumes: C1_perp ⊆ C2
% Outputs:
%   logical_X, logical_Z - k x n matrices (mod p) for logical X and Z

    % Step 1: Compute parity-check matrices (dual codes)
    H1 = computeParityCheck(C1, p); % This is C1_perp
    H2 = computeParityCheck(C2, p); % This is C2_perp

    % Step 2: Compute logical Z operators (C2 \ C1_perp)
    logical_Z = findLogicalOperators(C2, H1, p);

    % Step 3: Compute logical X operators (C1 \ C2_perp)
    logical_X = findLogicalOperators(C1, H2, p);
end

function H = computeParityCheck(G, p)
    % Compute parity-check matrix H such that G * H' = 0 mod p
    % Null space mod p
    n = size(G,2);
    syms x
    G = mod(G, p);
    % Find basis of nullspace of G over mod p
    H = null_modp(G, p);
end

function null_basis = null_modp(A, p)
    % Returns a basis for the null space of A mod p
    A = mod(A, p);
    n = size(A,2);
    R = rref_modp(A, p);
    pivots = find(any(R,2));
    free_vars = setdiff(1:n, pivots);
    null_basis = [];

    for i = free_vars
        v = zeros(n,1);
        v(i) = 1;
        for j = pivots
            v(j) = -R(j,i);
        end
        null_basis = [null_basis; mod(v',p)];
    end
end

function R = rref_modp(A, p)
    % Compute RREF over F_p
    A = mod(A, p);
    [m, n] = size(A);
    r = 1;
    for c = 1:n
        % Find pivot
        pivot_row = find(A(r:m, c), 1) + r - 1;
        if isempty(pivot_row), continue; end
        % Swap rows
        A([r pivot_row], :) = A([pivot_row r], :);
        % Normalize pivot
        inv_elem = modinv(A(r,c), p);
        A(r,:) = mod(A(r,:) * inv_elem, p);
        % Eliminate other entries
        for i = 1:m
            if i ~= r && A(i,c) ~= 0
                A(i,:) = mod(A(i,:) - A(i,c)*A(r,:), p);
            end
        end
        r = r + 1;
        if r > m, break; end
    end
    R = A;
end

function x = modinv(a, p)
    % Modular inverse of a mod p
    [g, x, ~] = gcd(a, p);
    if g ~= 1
        error('No modular inverse exists');
    end
    x = mod(x, p);
end

function logical_ops = findLogicalOperators(G, H_dual, p)
    % Find rows in G that are not in the row space of H_dual
    G = mod(G, p);
    H_dual = mod(H_dual, p);
    logical_ops = [];

    for i = 1:size(G,1)
        v = G(i,:)';
        % Check if v ∈ row space of H_dual
        A = [H_dual; v'];
        r1 = rank(mod(H_dual, p));
        r2 = rank(mod(A, p));
        if r2 > r1
            logical_ops = [logical_ops; v'];
        end
    end
end
