function G_short_sys = shortened_bch_generator_standard(n, k, t, shorten_len)
    % n - length of the original BCH code
    % k - dimension of the original BCH code
    % t - error-correcting capability
    % shorten_len - number of bits to shorten the code by
    
    % Generate the full BCH code generator polynomial in binary form
    bchGenPoly = bchgenpoly(n, k);
    bchGenPoly_bin = double(bchGenPoly.x);  % Convert Galois field to binary representation
    
    % Create a systematic generator matrix for the full code
    [~, G_full] = cyclgen(n, bchGenPoly_bin);  % Now using the binary form of the polynomial
    % disp(G_full);
    
    % If shorten_len is 0, return the full generator matrix
    if shorten_len == 0
        G_short = G_full;
    else
        % Shorten the generator matrix by removing columns
        G_short = G_full(:, 1:end-shorten_len);
        
        % Remove corresponding rows to match dimensions of the new message size
        G_short = G_short(1:k-shorten_len, :);
    end
    
    % Perform Gaussian elimination manually in GF(2)
    G_short_sys = gf2_rref(G_short);  % Custom rref in GF(2)

end

function G_sys = gf2_rref(G)
    % Perform row-reduced echelon form in GF(2)
    [rows, cols] = size(G);
    G_sys = G;  % Copy matrix to avoid modifying original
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
        
        % Swap rows
        G_sys([i, r], :) = G_sys([r, i], :);
        
        % Make the leading coefficient 1
        G_sys(r, :) = mod(G_sys(r, :), 2);
        
        % Subtract this row from others to make leading coefficient zero
        for i = 1:rows
            if i ~= r
                G_sys(i, :) = mod(G_sys(i, :) - G_sys(r, :) * G_sys(i, lead), 2);
            end
        end
        lead = lead + 1;
    end
end
