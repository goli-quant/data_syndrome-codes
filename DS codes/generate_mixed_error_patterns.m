function error_patterns = generate_mixed_error_patterns(n,t)
    % Define elements in GF(4)
    alpha = gf(2, 2);         % alpha in GF(4)
    alpha_squared = gf(3, 2); % alpha^2 in GF(4)
    elements = [1, alpha, alpha_squared]; % X = 1, Z = alpha, Y = alpha^2
    
    % Initialize array to store error patterns
    num_patterns = 0;
    for k = 1:t
        num_patterns = num_patterns + nchoosek(n, k) * 3^k; % Total patterns for all weights up to t
    end
    error_patterns = gf(zeros(num_patterns, n), 2);
    
    % Start filling in error patterns
    pattern_idx = 1;
    for error_weight = 1:t
        % Get all combinations of positions for errors of current weight
        pos_combinations = nchoosek(1:n, error_weight);
        
        % Iterate over each position combination
        for comb_idx = 1:size(pos_combinations, 1)
            positions = pos_combinations(comb_idx, :); % Current qubit positions for errors
            
            % Generate all combinations of Pauli errors (X, Z, Y) for these positions
            pauli_combinations = dec2base(0:3^error_weight-1, 3) - '0' + 1; % Converts to base-3
            
            for pauli_idx = 1:size(pauli_combinations, 1)
                current_pattern = gf(zeros(1, n), 2); % Initialize a single error pattern
                
                % Assign each Pauli error to the correct qubit position
                for pos_idx = 1:error_weight
                    qubit_pos = positions(pos_idx);
                    error_type = pauli_combinations(pauli_idx, pos_idx);
                    current_pattern(qubit_pos) = elements(error_type); % Set X, Z, or Y
                end
                
                % Store the generated pattern in the matrix
                error_patterns(pattern_idx, :) = current_pattern;
                pattern_idx = pattern_idx + 1;
            end
        end
    end
end
