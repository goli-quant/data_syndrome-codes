% Define the stabilizer matrix S and error vector e over GF(4)
alpha = gf(2, 2); % Define alpha as a root of 1 + x + x^2 in GF(4)
alpha_squared = gf(3, 2); % Explicitly define alpha^2

S = [
     1 0 0 alpha_squared alpha_squared 0 0 0 0 0 0 0 alpha 1 1 0 0 1 1 alpha_squared 0 0 alpha_squared alpha 1;
     0 1 0 alpha_squared 1 0 0 0 0 0 0 0 alpha_squared alpha alpha 0 0 alpha alpha_squared alpha 0 0 1 1 alpha_squared;
     0 0 1 alpha alpha_squared 0 0 0 0 0 0 0 alpha_squared alpha alpha 0 0 alpha alpha_squared alpha 0 0 1 1 alpha_squared;
     0 alpha 0 1 alpha_squared 0 0 0 0 0 0 0 1 alpha_squared alpha_squared 0 0 alpha_squared alpha 1 0 0 alpha alpha_squared alpha;
     alpha alpha 0 0 1 0 0 0 0 0 0 0 alpha 1 1 0 0 1 1 alpha_squared 0 0 alpha_squared alpha 1;
     0 0 0 0 0 1 0 0 alpha_squared alpha_squared 0 0 alpha_squared alpha alpha 0 0 alpha_squared alpha 1 0 0 alpha_squared alpha 1;
     0 0 0 0 0 0 1 0 alpha_squared 1 0 0 1 alpha_squared alpha_squared 0 0 1 1 alpha_squared 0 0 1 1 alpha_squared;
     0 0 0 0 0 0 0 1 alpha alpha_squared 0 0 1 alpha_squared alpha_squared 0 0 1 1 alpha_squared 0 0 1 1 alpha_squared;
     0 0 0 0 0 0 alpha 0 1 alpha_squared 0 0 alpha 1 1 0 0 alpha alpha_squared alpha 0 0 alpha alpha_squared alpha;
     0 0 0 0 0 alpha alpha 0 0 1 0 0 alpha_squared alpha alpha 0 0 alpha_squared alpha 1 0 0 alpha_squared alpha 1;
     0 0 0 0 0 0 0 0 0 0 1 0 alpha_squared alpha_squared 1 0 0 0 0 0 0 0 0 0 0;
     0 0 0 0 0 0 0 0 0 0 0 1 1 alpha 1 0 0 0 0 0 0 0 0 0 0;
     0 0 0 0 0 0 0 0 0 0 alpha 0 1 1 alpha 0 0 0 0 0 0 0 0 0 0;
     alpha 0 alpha alpha 0 0 0 0 0 0 0 0 alpha 1 1 0 0 1 1 alpha_squared 0 0 alpha_squared alpha 1;
     alpha 0 alpha alpha 0 alpha 0 alpha alpha 0 alpha 0 0 alpha 1 0 0 alpha alpha_squared alpha 0 0 0 0 0;
     0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 1 0 alpha_squared 1 alpha 0 0 0 0 0;
     0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 1 1 alpha alpha 0 0 0 0 0;
     0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 alpha 0 1 alpha_squared 1 0 0 0 0 0;
     0 0 0 0 0 alpha 0 alpha alpha 0 alpha alpha 0 0 alpha alpha 0 alpha 1 0 0 0 alpha_squared alpha 1;
     0 0 0 0 0 alpha 0 alpha alpha 0 alpha alpha 0 0 alpha alpha alpha 0 0 1 0 0 alpha_squared alpha 1;
     0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 1 0 alpha_squared 1 alpha;
     0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 1 1 alpha alpha;
     0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 alpha 0 1 alpha_squared 1;
     0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 alpha alpha 1 1
];

[m,n] = size(S); % No. of stabilizers and length of the code
t = 4; % Error correcting capability of the [[25,1,9]] quantum code
d = 2*t+1; % Distance of the code

n_1 = 47;
k_1 = m;
% Find the generator polynomial for the cyclic code
genPoly_1 = cyclpoly(n_1, k_1);
% genPoly_2 = cyclpoly(n, k_2);

% Generate the generator matrix G
[H_1,G_1] = cyclgen(n_1, genPoly_1); %[15,11,3] cyclic code
A = G_1(:,1:n_1-k_1);
r = size(A,2);
H_ds = [S, eye(m), zeros(m, r); A' * S, zeros(r, m), eye(r)];

error_matrix = transpose(generateDSCodeErrors(n, m, r, d));  

% File to save syndromes
filename = 'syndromes_25_1_9.mat';
save(filename, '-v7.3');

matObj = matfile(filename, 'Writable', true);

% Check if the 'syndromes' field exists
if isprop(matObj, 'syndromes')
    syndromes = matObj.syndromes; % Load existing syndromes
else
    syndromes = []; % Initialize if not present
end

for i = 1:size(error_matrix, 2)
    % Calculate the syndrome for the current error pattern
    syndrome = computeSyndrome(error_matrix(:, i), S, n, 0, 0);
    syndromes = [syndromes, syndrome]; % Append new syndrome
    matObj.syndromes = syndromes; % Save back to file
    data = load(filename, 'syndromes');
end

count = checkUniqueness(filename);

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
        % % Dot product over GF(2) for the second part
        % for k = n+1:n+m+r
        %    if(S(i, k) == 1 && e(k) == 1)
        %     temp = temp + 1;
        %    end 
        % end
        syndrome(i) = mod(temp, 2); % Assign computed syndrome for row i
    end
end

% function count = checkUniqueness(syndrome_matrix)
% 
%     [~, ia, ~] = unique(syndrome_matrix', 'rows', 'stable');
%      count = size(syndrome_matrix, 2) - numel(ia);  
% end

% Function to check uniqueness of syndromes from the saved .mat file
function count = checkUniqueness(filename)
    % Initialize counts for non-unique syndromes
    count= 0;
  
    % Access the file using matfile for efficient partial loading
    data = matfile(filename);

    % Check uniqueness of bit-flip syndromes
    if isprop(data, 'syndromes')
        syndromes = data.syndromes;
        % Use unique to check for duplicate columns
        [~, ia, ~] = unique(syndromes', 'rows', 'stable');
        count = size(syndromes, 2) - numel(ia);  % Non-unique count
    else
        disp('syndromes not found in file.');
    end
end