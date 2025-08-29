% [[13,1,5:11]] Global 2-error correcting DS code which can correct all
% patterns of wt(e|f) <= 2.
alpha = gf(2, 2); % Define alpha as a root of 1 + x + x^2 in GF(4)
alpha_squared = gf(3, 2); % Explicitly define alpha^2

S = [ 1 0 0 0 0 0 alpha alpha_squared 1 0 0 alpha_squared alpha_squared;
    0 1 0 0 0 0 1 alpha alpha_squared 0 1 1 0;
    0 0 1 0 0 0 0 alpha_squared alpha_squared alpha_squared 0 alpha_squared 1;
    0 0 0 1 0 0 alpha alpha_squared 0 alpha_squared alpha_squared alpha_squared 0;
    0 0 0 0 1 0 0 1 1 0 alpha_squared alpha alpha_squared;
    0 0 0 0 0 1 1 alpha_squared 0 0 1 alpha_squared 1;
    0 0 0 alpha 0 0 1 1 alpha 1 0 0 alpha;
    alpha 0 0 alpha 0 0 alpha 1 1 0 1 alpha alpha;
    0 0 0 0 0 alpha 0 alpha 1 1 alpha_squared 0 alpha;
    alpha 0 alpha 0 0 alpha 0 alpha alpha 1 0 alpha_squared 1;
    alpha alpha alpha 0 0 alpha 0 0 alpha alpha 1 0 alpha_squared;
    0 alpha 0 alpha alpha alpha alpha alpha alpha 0 alpha 1 alpha
];

[m,n] = size(S); % No. of stabilizers and length of the code
t_d = 2; % Error correcting capability of the [[13,1,5]] quantum code

% SM code as [23,12,7] cyclic code
n_1 = 23;
k = 12;
pol = cyclpoly(n_1,k); % Gives the polynomial co-efficients in g(X) = g_(n-1)X^n-1+g_(n-2)X^n-2...+g_0
pol = flip(pol); % Gives the polynomial co-efficients in g(X) = g_0+...g_(n-1)X^n-1+g_(n-2)X^n-2
[H,G,k] = cyclgen(n_1,pol); % Generator and parity check matrices of the SM code which is a cyclic code
t_m = 3;

A = G(:,1:n_1-k);
r = size(A, 2);
H_ds = [S, eye(m), zeros(m, r); A' * S, zeros(r, m), eye(r)];

% File to save syndromes
filename = 'syndromes_13_1_5.mat';
save(filename, '-v7.3');

matObj = matfile(filename, 'Writable', true);

saveSyndromesToFile(H_ds,n,m,r, t_d,t_m, filename);

function saveSyndromesToFile(S,n,m,r,t_d,t_m, filename)
    % Ensure the file exists before appending
    if ~isfile(filename)
        save(filename, '-v7.3');
    end

    % Generate and save bit-flip syndromes in parallel
    for i = 0:t_d
       for j=1:t_m 
        % Generate bit-flip error patterns of weight i
        errorPatterns = transpose(generateDSCodeError_tm(n, m, r, i, j));
        disp(['Generated errors of weight ', num2str(i+j), ' of ', num2str(size(errorPatterns,2))]);
        % Calculate syndromes for these error patterns
        syndromes = [];
        for k = 1: size(errorPatterns,2)
           syndromes = computeSyndrome(errorPatterns(:, k), S, n, m, r);
        end
        % Save syndromes locally for each worker
        saveSyndromes(syndromes, i,j, filename);
       end 
    end

    disp('Syndrome generation and saving completed.');
    combineSyndromes(filename, t_d, t_m);
end

function combineSyndromes(filename, t_d,t_m)
    % Access the MAT-file for appending
    file = matfile(filename, 'Writable', true);

    % Initialize or retrieve combined bit-flip syndromes
    if ~isprop(file, 'syndromes')
        file.syndromes = [];  % Initialize if not already present
    end

    % Combine all bit-flip syndromes
    for i = 0:t_d
       for j = 1: t_m 
         % Load individual syndromes dynamically
         varName = ['syndromes_weight_', num2str(i),'_',num2str(j)];
         tempData = load(filename, varName);
        
         % Append the loaded syndromes
         if isfield(tempData, varName)
            file.syndromes = [file.syndromes, tempData.(varName)];
         else
            disp(['Variable ', varName, ' not found in file.']);
         end
       end
    end
    disp('Combined all syndromes.');
end

% Function to save syndromes to a file (worker-specific chunks)
function saveSyndromes(syndromes, i,j, filename)
    varName = ['syndromes_weight_', num2str(i),'_',num2str(j)];
    S.(varName) = syndromes; % Create a struct for dynamic variable naming
    save(filename, '-struct', 'S', '-append');
    disp(['Saved syndromes for weight ', num2str(i+j)]);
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
        % Dot product over GF(2) for the second part
        for k = n+1:n+m+r
           if(S(i, k) == 1 && e(k) == 1)
            temp = temp + 1;
           end 
        end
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