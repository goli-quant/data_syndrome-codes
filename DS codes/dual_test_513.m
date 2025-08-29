% Define GF(4) elements
alpha = gf(2, 2); % Define alpha as a root of 1 + x + x^2 in GF(4)
alpha_squared = alpha^2; % Equivalent to \bar{\omega} in your notation

n = 5; % Length of the code
S = [1 alpha alpha 1 0;
     0 1 alpha alpha 1;
     1 0 1 alpha alpha;
     alpha 1 0 1 alpha;
     ];


A = [1 1 0;
     0 1 1;
     1 0 1;
     1 1 1
     ];

H_ds = [S, eye(m), zeros(m, r); A' * S, zeros(r, m), eye(r)];
% Construct the matrix with elements in GF(4)
G_DS = [
    1, alpha, alpha, 1, 0, 0, 0, 0, 0, 0, 0, 0;
    0, 1, alpha, alpha, 1, 0, 0, 0, 0, 0, 0, 0;
    1, 0, 1, alpha, alpha, 0, 0, 0, 0, 0, 0, 0;
    alpha, 1, 0, 1, alpha, 0, 0, 0, 0, 0, 0, 0;
    alpha, 0, 0, alpha, 1, 0, 0, 0, 0, 0, 0, 0;
    alpha, alpha, alpha, alpha, alpha, 0, 0, 0, 0, 0, 0, 0;
    0, 1, 0, 0, 0, 1, 0, 0, 0, 1, 1, 0;
    0, 0, 0, 0, alpha, 0, 1, 0, 0, 0, 1, 1;
    0, 0, alpha, 0, 0, 0, 0, 1, 0, 1, 0, 1;
    1, 0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 1
];

S = [
    1, alpha, alpha, 1, 0, 0, 0, 0, 0, 0, 0, 0;
    0, 1, alpha, alpha, 1, 0, 0, 0, 0, 0, 0, 0;
    1, 0, 1, alpha, alpha, 0, 0, 0, 0, 0, 0, 0;
    alpha, 1, 0, 1, alpha, 0, 0, 0, 0, 0, 0, 0;  
];


% Number of basis vectors and vector length
[num_basis_vectors_dual, vector_length_d] = size(G_DS);
[num_basis_vectors, vector_length] = size(S);


dual_codewords = gen_vector_span(G_DS, num_basis_vectors_dual, vector_length_d);
stabilizers = gen_vector_span(S, num_basis_vectors, vector_length);
error_span_cs = gen_vector_span(G_DS(5:10,:),5, vector_length);

difference_set = dual_codewords;
% Iterate over each row of stabilizers and remove matching rows from difference_set
for i = 1:size(stabilizers, 1)
    % Find rows in difference_set matching the current stabilizer row
    difference_set = difference_set(~all(difference_set == stabilizers(i, :), 2), :);
end


% Compute the weight of each vector in the difference set
weights = arrayfun(@(row) sum(difference_set(row, :) ~= 0), 1:size(difference_set, 1));
weights_error = arrayfun(@(row) nnz(error_span_cs(row, :) ~= 0), 2:size(error_span_cs, 1));

% Find the minimum weight
min_weight = min(weights);
min_cs = min(weights_error);
% Display the minimum weight
fprintf('The minimum weight of the difference set is %d.\n', min_weight);


[m,r] = size(A);
syndrome_matrix = zeros(m + r, size(dual_codewords, 1)); % Initialize syndrome matrix

% Compute the syndromes for each error vector in error_matrix
for i = 1:size(dual_codewords, 1)
    syndrome_matrix(:, i) = computeSyndrome(dual_codewords(i, :), H_ds, n, m, r); % Call your function
end  



% Generate all binary combinations
function vector_span = gen_vector_span(G_DS, num_basis_vectors, vector_length)
    % Prepare to store all combinations (2^num_basis_vectors possible combinations over GF(2))
    vector_span = gf(zeros(2^num_basis_vectors, vector_length), 2);
    for i = 0:(2^num_basis_vectors - 1)
       % Binary representation of i for GF(2) coefficients
       coefficients = gf(de2bi(i, num_basis_vectors, 'left-msb'), 2);
       % Initialize the combination as a zero vector in GF(4)
       combination = gf(zeros(1, vector_length), 2);
    
       % Compute the linear combination manually
       for j = 1:num_basis_vectors
        combination = combination + coefficients(j) * G_DS(j, :);
       end
       % Store the computed vector
       vector_span(i + 1, :) = combination;
   end

end

% Compute Syndrome function
function syndrome = computeSyndrome(e, S, n, m, r)
    syndrome = zeros(size(S, 1), 1); % Initialize syndrome as a binary vector

    % Symplectic inner product over GF(4) for the first part
    for i = 1:size(S, 1) % Loop over each row of S
        temp = 0; % Initialize temp for symplectic product
        for j = 1:n   % Loop over each element in row i for GF(4) part
            if S(i, j) ~= 0 && e(j) ~= 0 && S(i, j) ~= e(j)
                % Assuming we are doing a symplectic product
                temp = temp + 1; 
            end    
        end
        
        % Dot product over GF(2) for the second part
        for k = n+1:n+m+r
           if(S(i, k)* e(k) == 1)
            temp = temp + 1;
           end 
        end
        syndrome(i) = mod(temp, 2); % Assign computed syndrome for row i
    end
end

