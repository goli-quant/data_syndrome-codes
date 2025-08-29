function G_shorten = reed_muller_standard_form(r, m, s)
    % Generate the Reed-Muller code generator matrix in systematic form
    % RM(r,m): r is the order, m is the number of variables
    
    n = 2^m; % Code length
    k = sum(arrayfun(@(i) nchoosek(m, i), 0:r)); % Dimension
    
    % Step 1: Generate the generator matrix G
    G = zeros(k, n);
    row = 1;
    
    % Generate the truth table for all binary vectors of length m
    A = de2bi(0:n-1, m, 'left-msb')';
    
    % Include the constant 1 (monomial of degree 0)
    G(row, :) = ones(1, n);
    row = row + 1;
    
    if r > 0
        % Include linear terms
        for i = 1:m
            G(row, :) = A(i, :);
            row = row + 1;
        end
        
        % Include higher-degree terms (degree <= r)
        for degree = 2:r
            terms = nchoosek(1:m, degree);
            for i = 1:size(terms, 1)
                G(row, :) = prod(A(terms(i, :), :), 1);
                row = row + 1;
            end
        end
    end 
    
    % Convert to binary (GF(2))
    G = mod(G, 2);
   

    % Step 3: Perform Gaussian elimination to bring G to systematic form
    G_sys = gf2_rref_column_swaps(G);  % Convert to systematic form with column swaps

    % Step 2: Shorten the generator matrix if s > 0
    if s > 0
        % Remove s columns from the end
        G_shorten = G_sys(:, s+1:end);
        
        % Remove corresponding rows to match the new dimensions
        G_shorten = G_shorten(s+1:end, :);
    else
        G_shorten = G_sys;
    end
end

function G_sys = gf2_rref_column_swaps(G)
    % Perform Gaussian elimination in GF(2) and adjust columns to achieve systematic form
    [rows, cols] = size(G);
    G_sys = G; % Copy matrix to avoid modifying the original
    lead = 1;
    for r = 1:rows
        if cols < lead
            return;
        end
        i = r;
        while G_sys(i, lead) == 0
            i = i + 1;
            if i > rows
                i = r;
                lead = lead + 1;
                if cols < lead
                    return;
                end
            end
        end
        
        % Swap rows to make the lead element 1
        if i ~= r
            G_sys([i, r], :) = G_sys([r, i], :);
        end
        
        % Normalize the leading entry to 1
        G_sys(r, :) = mod(G_sys(r, :), 2);
        
        % Eliminate other entries in the current column
        for i = 1:rows
            if i ~= r
                G_sys(i, :) = mod(G_sys(i, :) - G_sys(r, :) * G_sys(i, lead), 2);
            end
        end
        lead = lead + 1;
    end

    % Step 4: Ensure columns are swapped to form the identity matrix for the systematic part
    for i = 1:rows
        if G_sys(i, i) == 0
            for j = i+1:cols
                if G_sys(i, j) == 1
                    % Swap columns
                    G_sys(:, [i, j]) = G_sys(:, [j, i]);
                    break;
                end
            end
        end
    end
end
