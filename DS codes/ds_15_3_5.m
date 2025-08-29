% [[15,3,5:11]] Global 2-error correcting DS code which can correct all
% patterns of wt(e|f) <= 2.
alpha = gf(2, 2); % Define alpha as a root of 1 + x + x^2 in GF(4)
alpha_squared = gf(3, 2); % Explicitly define alpha^2

S = [ 1 0 0 0 0 0 0 alpha_squared alpha_squared alpha_squared alpha alpha_squared 0 alpha 1;
      0 1 0 0 0 0 alpha_squared 1 1 alpha_squared alpha_squared alpha alpha alpha 1;
      0 0 1 0 0 0 alpha_squared alpha alpha_squared alpha alpha_squared alpha_squared alpha_squared alpha_squared 1;
      0 0 0 1 0 0 alpha_squared alpha 0 alpha_squared alpha alpha_squared alpha 1 0;
      0 0 0 0 1 0 0 alpha_squared alpha 0 alpha_squared alpha alpha_squared 1 1;
      0 0 0 0 0 1 alpha_squared 1 1 0 0 alpha_squared alpha_squared 1 alpha;
      0 alpha 0 0 0 0 1 alpha alpha 1 1 alpha_squared alpha_squared 1 alpha_squared;
      0 alpha 0 alpha 0 0 0 1 alpha 0 alpha alpha 0 alpha alpha_squared;
      0 alpha 0 alpha alpha 0 0 0 1 0 alpha_squared 1 1 1 0;
      alpha 0 0 0 alpha 0 0 0 alpha 1 alpha alpha 1 alpha 0;
      0 alpha alpha 0 alpha 0 0 0 0 alpha 1 1 alpha_squared 0 alpha_squared;
      alpha 0 alpha 0 0 alpha 0 0 alpha alpha alpha 1 0 0 1
];

[m,n] = size(S); % No. of stabilizers and length of the code
t = 2; % Error correcting capability of the [[13,1,5]] quantum code

% SM code as [21,12,3] cyclic code
n_1 = 23;
k = 12;
pol = cyclpoly(n_1,k); % Gives the polynomial co-efficients in g(X) = g_(n-1)X^n-1+g_(n-2)X^n-2...+g_0
pol = flip(pol); % Gives the polynomial co-efficients in g(X) = g_0+...g_(n-1)X^n-1+g_(n-2)X^n-2
[H,G,k] = cyclgen(n_1,pol); % Generator and parity check matrices of the SM code which is a cyclic code


A = G(:,1:n_1-k);
r = size(A, 2);
H_ds = [S, eye(m), zeros(m, r); A' * S, zeros(r, m), eye(r)];

k1 = 1; % Single errors 
k2 = 2; % Double errors

% This is by taking Classical Parity check matrix as 
combinations1 = nchoosek(1:m+r, k1);
combinations2 = nchoosek(1:m+r, k2);


% Create a matrix to store the binary vectors
matrix1 = gf(zeros(size(combinations1, 1),n+m+r),2); % Single X and Z errors
matrix2 = gf(zeros(size(combinations2, 1), n+m+r),2); % double X and Z errors

% Set the corresponding elements to 1 in each row
for i = 1:size(combinations1,1)
    matrix1(i,n+combinations1(i,:)) = 1;
end

for i = 1:size(combinations2, 1)
    matrix2(i, n+combinations2(i, :)) = 1;
end

data_errors_util = transpose(generate_mixed_error_patterns(n,t));
data_errors = [data_errors_util; gf(zeros(m+r,size(data_errors_util,2)),2)];
msmt_errors = [matrix1',matrix2'];
single_msmt_errors = matrix1';

single_data_errors_util = transpose(generate_mixed_error_patterns(n,1));
single_data_errors = [single_data_errors_util; gf(zeros(m+r,size(single_data_errors_util,2)),2)];
data_msmt_errors = gf(zeros(n+m+r, size(single_data_errors,2)*size(matrix1,1)),2);

temp_e = 1;
for i = 1:size(single_data_errors,2)
    for j = 1:size(matrix1,1)
        data_msmt_errors(:,temp_e) = single_data_errors(:,i) + single_msmt_errors(:,j);
        temp_e = temp_e+1;
    end
end    

error_matrix = [data_errors, msmt_errors, data_msmt_errors];
syndrome_matrix = zeros(m+r, size(error_matrix', 2));
for i = 1:size(error_matrix, 2)
    syndrome_matrix(:, i) = computeSyndrome(error_matrix(:, i), H_ds, n, m, r); % Call your function
end    
  
[isUnique, count] = hasUniqueColumns(syndrome_matrix);

if count == 0
    disp('Matrix has unique columns.');
else
    disp(count);
end

d = find_minimum_distance(H);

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
           if(S(i, k) == 1 && e(k) == 1)
            temp = temp + 1;
           end 
        end
        syndrome(i) = mod(temp, 2); % Assign computed syndrome for row i
    end
end

function [isUnique,count] = hasUniqueColumns(matrix)
    % Get the number of columns in the matrix
    numColumns = size(matrix, 2);

    isUnique = true; % Assume columns are unique initially
    count = 0;
    for i = 1:numColumns
        for j = i+1:numColumns
            % Compare each column with all other columns
            if isequal(matrix(:, i), matrix(:, j))
                count = count+1;
            end
        end
    end
end

function d_min = find_minimum_distance(H)
    % Get the number of columns in H (length of the code)
    [~, n] = size(H);
    
    % Initialize minimum distance to a large number
    d_min = n + 1; % No codeword can have weight larger than n
    
    % Loop over all combinations of 2 to n columns in H
    for weight = 2:n
        combs = nchoosek(1:n, weight); % Get all column combinations of size 'weight'
        
        % Check each combination
        for i = 1:size(combs, 1)
            % Sum the selected columns
            col_sum = sum(H(:, combs(i, :)), 2);
            
            % Check if the sum is zero (mod 2), indicating linear dependence
            if all(mod(col_sum, 2) == 0)
                % Update minimum distance if a new smaller weight is found
                d_min = weight;
                return; % Found the minimum distance, no need to continue
            end
        end
    end
end   
