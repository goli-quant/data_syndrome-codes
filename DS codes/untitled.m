close all 
clear

n = 60; % Length of each binary vector
k1 = 1; % Single errors 
k2 = 2; % Double errors

% This is by taking Classical Parity check matrix as 
combinations1 = nchoosek(1:n, k1);
combinations2 = nchoosek(1:n, k2);


% Create a matrix to store the binary vectors
matrix1 = zeros(size(combinations1, 1),n); % Single X and Z errors
matrix2 = zeros(size(combinations2, 1), n); % double X and Z errors

% Set the corresponding elements to 1 in each row
for i = 1:size(combinations1,1)
    matrix1(i,combinations1(i,:)) = 1;
end
 
for i = 1:size(combinations2, 1)
    matrix2(i, combinations2(i, :)) = 1;
end

P = transpose([matrix1; matrix2]);
writematrix(P, 'errormatrix.txt','Delimiter','\t');
H = readmatrix("double_error_qds_H.txt");
S = mod(H * P,2);
writematrix(S,'syndrome.txt','Delimiter','\t');


[isUnique, count] = hasUniqueColumns(S);

if count == 0
    disp('Matrix has unique columns.');
else
    disp(count);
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
                %isUnique = false; % If a match is found, columns are not unique
                %disp(i);
                %disp(j);
                count = count+1;
            end
        end
    end
end
