function errorPatterns = generateDSCodeErrors(n, m, r, d)
    % n: Number of data qubits
    % m+r: Number of measurement qubits
    % d: Code distance (minimum distance of the DS code)
    
    t_max = floor((d-1) / 2); % Maximum correctable errors
    totalErrors = [];     % Initialize matrix to hold all error patterns
    
    % Iterate over combined weights of data and measurement errors
    for t_total = 0:t_max
        for t_data = 0:t_total
            t_meas = t_total - t_data;
            
            % Generate data errors
            if t_data <= t_max
                dataErrors = generateGF4Errors(n, t_data);
            else
                dataErrors = zeros(0, n); % No valid data errors for this weight
            end
            
            % Generate measurement errors
            if t_meas <= t_max
                measErrors = generateGF2Errors(m + r, t_meas);
            else
                measErrors = zeros(0, m + r); % No valid measurement errors for this weight
            end
            
            % Combine data and measurement errors
            for i = 1:size(dataErrors, 1)
                for j = 1:size(measErrors, 1)
                    % Concatenate data and measurement errors
                    combinedError = [dataErrors(i, :), measErrors(j, :)];
                    totalErrors = [totalErrors; combinedError]; %#ok<AGROW> % Append as a row
                end
            end
        end
    end
    errorPatterns = totalErrors; % Convert to final output
end

function gf4Errors = generateGF4Errors(n, weight)
    % Generate all GF(4) errors of a given weight over n positions
    gf4Errors = [];
    if weight == 0
        gf4Errors = zeros(1, n); % No errors case
        return;
    end
    
    positions = nchoosek(1:n, weight); % All combinations of positions
    values = [1, 2, 3];                % GF(4) values (excluding 0)
    valueCombos = generateValueCombos(values, weight); % Generate all GF(4) value combinations
    
    for p = 1:size(positions, 1)
        for v = 1:size(valueCombos, 1)
            temp = zeros(1, n);
            temp(positions(p, :)) = valueCombos(v, :);
            gf4Errors = [gf4Errors; temp];
        end
    end
end

function gf2Errors = generateGF2Errors(n, weight)
    % Generate all GF(2) errors of a given weight over n positions
    gf2Errors = [];
    if weight == 0
        gf2Errors = zeros(1, n); % No errors case
        return;
    end
    
    positions = nchoosek(1:n, weight); % All combinations of positions
    for p = 1:size(positions, 1)
        temp = zeros(1, n);
        temp(positions(p, :)) = 1;
        gf2Errors = [gf2Errors; temp];
    end
end

function combos = generateValueCombos(values, weight)
    % Generate all combinations of GF(4) values of a given weight
    [X{1:weight}] = ndgrid(values);
    combos = reshape(cat(weight + 1, X{:}), [], weight);
end
