% Define the stabilizer matrix S and error vector e over GF(4)
alpha = gf(2, 2); % Define alpha as a root of 1 + x + x^2 in GF(4)
n = 5; % Length of the code
S = [1 alpha alpha 1 0;
     0 1 alpha alpha 1;
     1 0 1 alpha alpha;
     alpha 1 0 1 alpha;
     ];

m = size(S, 1);
sm = shortened_bch_generator_standard(15, 5, 3, 1);
A = sm(:, m+1:end);
r = size(A, 2);
H_ds = [S, eye(m), zeros(m, r); A' * S, zeros(r, m), eye(r)];

% Define elements in GF(4)
alpha_squared = gf(3, 2); % Explicitly define alpha^2
elements = [1, alpha, alpha_squared]; % Define elements correctly
 

error_matrix = [];
t_d = 3;
t_m = 0;

for i=0:t_d
    for j = 0:t_m
        errorPatterns = generateDSCodeError_tm(n, m, r, i, j);
        error_matrix = [error_matrix;errorPatterns];
    end
end 
   
syndrome_matrix = zeros(m + r, size(error_matrix', 2)); % Initialize syndrome matrix

% Compute the syndromes for each error vector in error_matrix
for i = 1:size(error_matrix, 1)
    syndrome_matrix(:, i) = computeSyndrome(error_matrix(i, :), H_ds, n, m, r); % Call your function
end    
  
[isUnique, count] = hasUniqueColumns(syndrome_matrix);

syndrome_matrix_per = syndrome_matrix';
error_matrix_per = error_matrix';

if count == 0
    disp('Matrix has unique columns.');
else
    disp(count);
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


