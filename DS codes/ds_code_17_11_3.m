% Define the stabilizer matrix S and error vector e over GF(4)
alpha = gf(2, 2); % Define alpha as a root of 1 + x + x^2 in GF(4)
alpha_squared = gf(3, 2); % Explicitly define alpha^2

X = 'X';
Y = 'Y';
Z = 'Z';
I = 'I';
stb = [
      X X I Y X X Y Y X X X I I I Z Z Z;
      X Y I X Y X X Z Z Z Z X X X I I I;
      X Z I X X Y Z X I I I Z Z Z X X X; 
      Z I X Y Z Z X Z Y I Z Y I Z Y I Z;
      Z I Y Z Y Z Y X Z Y I Z Y I Z Y I;
      Z I Z Z Z Y Z Y I Z Y I Z Y I Z Y
    ];
S = [ 
   1   1   0   alpha_squared   1   1   alpha_squared   alpha_squared   1   1   1   0   0   0   alpha   alpha   alpha
   1   alpha_squared   0   1   alpha_squared   1   1   alpha   alpha   alpha   alpha   1   1   1   0   0   0
   1   alpha   0   1   1   alpha_squared   alpha   1   0   0   0   alpha   alpha   alpha   1   1   1
   alpha   0   1   alpha_squared   alpha   alpha   1   alpha   alpha_squared   0   alpha   alpha_squared   0   alpha   alpha_squared   0   alpha
   alpha   0   alpha_squared   alpha   alpha_squared   alpha   alpha_squared   1   alpha   alpha_squared   0   alpha   alpha_squared   0   alpha   alpha_squared   0
   alpha   0   alpha   alpha   alpha   alpha_squared   alpha   alpha_squared   0   alpha   alpha_squared   0   alpha   alpha_squared   0   alpha   alpha_squared
     ];
[m,n] = size(stb);
A = [1;
     1;
     1;
     1;
     1;
     1;
     1
     ];
% r = size(A, 2);
% H_ds = [S, eye(m), zeros(m, r); A' * S, zeros(r, m), eye(r)];
H_ds = [S, eye(m)];
r = 0;

elements = [1, alpha, alpha_squared]; % Define elements correctly

% Initialize matrices for single X, Z, Y errors
matrix1 = gf(zeros(n+m+r, n), 2); % Single X errors (1)
matrix2 = gf(zeros(n+m+r, n), 2); % Single Z errors (alpha)
matrix3 = gf(zeros(n+m+r, n), 2); % Single Y errors (alpha^2)
matrix4 = zeros(n+m+r, m); % Single bit measurement errors 
% Set the corresponding elements in each row
for i = 1:n
    matrix1(i, i) = elements(1); % Set position to 1 for X error
    matrix2(i, i) = elements(2); % Set position to alpha for Z error
    matrix3(i, i) = elements(3); % Set position to alpha^2 for Y error
end

for i = 1: m+r
    matrix4(n+i,i) = 1;
end  

error_matrix = [matrix1, matrix2, matrix3, matrix4];
% single_error_size = size(error_matrix,2);
% 
% for i = 1:3*n
%     for j = 1:(m+r)
%         error_matrix(:,single_error_size+j) = error_matrix(:,i)+matrix4(:,j);
%     end 
%     single_error_size = size(error_matrix,2);
% end    
% syndrome_matrix = zeros(m + r, size(error_matrix, 2)); % Initialize syndrome matrix

% Compute the syndromes for each error vector in error_matrix
syndrome_matrix = zeros(m+r, size(error_matrix, 2));
for i = 1:size(error_matrix, 2)
    syndrome_matrix(:, i) = computeSyndrome(error_matrix(:, i), H_ds, n, m, r); % Call your function
end    
  
[isUnique, count] = hasUniqueColumns(syndrome_matrix);

if count == 0
    disp('Matrix has unique columns.');
else
    disp(count);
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
                disp(i);
                disp(j);

            end
        end
    end
end


