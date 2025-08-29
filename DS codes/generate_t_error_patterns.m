function error_patterns = generate_t_error_patterns(n, t)
    % Define elements in GF(4)
    alpha = gf(2, 2);         % alpha in GF(4)
    alpha_squared = gf(3, 2); % alpha^2 in GF(4)
    elements = [1, alpha, alpha_squared]; % X = 1, Z = alpha, Y = alpha^2

    % Calculate the total number of patterns for weight t
    num_patterns = nchoosek(n, t) * 3^t;

    % Initialize array to store error patterns
    error_patterns = gf(zeros(num_patterns, n), 2);

    % Get all combinations of positions for errors of weight t
    pos_combinations = nchoosek(1:n, t);

    % Initialize index for storing patterns
    pattern_idx = 1;

    % Iterate over each combination of positions
    for comb_idx = 1:size(pos_combinations, 1)
        positions = pos_combinations(comb_idx, :); % Current positions for errors

        % Generate all combinations of Pauli errors (X, Z, Y) for these positions
        pauli_combinations = dec2base(0:3^t-1, 3) - '0' + 1; % Base-3 representation

        % Iterate over all Pauli combinations
        for pauli_idx = 1:size(pauli_combinations, 1)
            % Initialize a single error pattern
            current_pattern = gf(zeros(1, n), 2);

            % Assign Pauli errors to the selected positions
            for pos_idx = 1:t
                current_pattern(positions(pos_idx)) = elements(pauli_combinations(pauli_idx, pos_idx));
            end

            % Store the generated pattern
            error_patterns(pattern_idx, :) = current_pattern;
            pattern_idx = pattern_idx + 1;
        end
    end
end
