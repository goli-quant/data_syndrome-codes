function errorPatterns = generateRandomDSCodeErrors(n, m, r, d, numSamples)
    % n: Number of data qubits
    % m+r: Number of measurement qubits
    % d: Code distance
    % numSamples: Number of random error patterns to generate
    
    t_max = floor((d-1) / 2); % Maximum correctable errors
    errorPatterns = zeros(numSamples, n + m + r); % Preallocate matrix for random patterns
    
    for i = 1:numSamples
        % Randomly distribute total errors between data and measurement
        t_total = randi([0, t_max]); % Total number of errors
        t_data = randi([0, t_total]); % Errors on data qubits
        t_meas = t_total - t_data;   % Remaining errors on measurement qubits
        
        % Generate random data errors (GF(4))
        dataError = zeros(1, n);
        if t_data > 0
            positions = randperm(n, t_data); % Random positions
            values = randi([1, 3], 1, t_data); % Random GF(4) values (1, 2, 3)
            dataError(positions) = values;
        end
        
        % Generate random measurement errors (GF(2))
        measError = zeros(1, m + r);
        if t_meas > 0
            positions = randperm(m + r, t_meas); % Random positions
            measError(positions) = 1;
        end
        
        % Combine data and measurement errors
        errorPatterns(i, :) = [dataError, measError];
    end
end
