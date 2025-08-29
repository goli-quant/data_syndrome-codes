function errorPatterns = generateDSCodeErrorsBatch(n, m, r, d, batchSize)
    % n: Number of data qubits
    % m+r: Number of measurement qubits
    % d: Code distance (minimum distance of the DS code)
    % batchSize: Number of combinations processed in a single batch
    
    t_max = floor((d-1) / 2); % Maximum correctable errors
    gf4Values = [1, 2, 3];    % GF(4) non-zero values
    totalErrors = cell(t_max + 1, 1); % Cell array to store results per t_total

    % Loop over total weights
    for t_total = 0:t_max
        currentErrors = []; % Temporary storage for this weight
        for t_data = 0:t_total
            t_meas = t_total - t_data;

            % Generate data errors
            if t_data <= t_max
                dataErrors = generateGF4Errors(n, t_data, gf4Values);
            else
                dataErrors = zeros(0, n); % No valid data errors for this weight
            end

            % Generate measurement errors
            if t_meas <= t_max
                measErrors = generateGF2Errors(m + r, t_meas);
            else
                measErrors = zeros(0, m + r); % No valid measurement errors for this weight
            end

            % Batch processing for combining data and measurement errors
            if ~isempty(dataErrors) && ~isempty(measErrors)
                numData = size(dataErrors, 1);
                numMeas = size(measErrors, 1);
                
                % Process in batches
                for dataIdx = 1:batchSize:numData
                    for measIdx = 1:batchSize:numMeas
                        dataBatch = dataErrors(dataIdx:min(dataIdx+batchSize-1, numData), :);
                        measBatch = measErrors(measIdx:min(measIdx+batchSize-1, numMeas), :);
                        
                        % Combine batches
                        [dataGrid, measGrid] = ndgrid(1:size(dataBatch, 1), 1:size(measBatch, 1));
                        combined = [dataBatch(dataGrid(:), :), measBatch(measGrid(:), :)];
                        
                        % Append to current errors
                        currentErrors = [currentErrors; combined]; %#ok<AGROW>
                    end
                end
            end
        end
        totalErrors{t_total + 1} = currentErrors; % Store results
    end

    % Combine all results from the cell array
    errorPatterns = vertcat(totalErrors{:});
end

% Supporting functions remain unchanged
function gf4Errors = generateGF4Errors(n, weight, values)
    if weight == 0
        gf4Errors = zeros(1, n);
        return;
    end
    positions = nchoosek(1:n, weight);
    valueCombos = generateValueCombos(values, weight);
    numCombos = size(valueCombos, 1);
    gf4Errors = zeros(size(positions, 1) * numCombos, n);

    idx = 1;
    for p = 1:size(positions, 1)
        for v = 1:numCombos
            temp = zeros(1, n);
            temp(positions(p, :)) = valueCombos(v, :);
            gf4Errors(idx, :) = temp;
            idx = idx + 1;
        end
    end
end

function gf2Errors = generateGF2Errors(n, weight)
    if weight == 0
        gf2Errors = zeros(1, n);
        return;
    end
    positions = nchoosek(1:n, weight);
    gf2Errors = zeros(size(positions, 1), n);
    for p = 1:size(positions, 1)
        temp = zeros(1, n);
        temp(positions(p, :)) = 1;
        gf2Errors(p, :) = temp;
    end
end

function combos = generateValueCombos(values, weight)
    [X{1:weight}] = ndgrid(values);
    combos = reshape(cat(weight + 1, X{:}), [], weight);
end
