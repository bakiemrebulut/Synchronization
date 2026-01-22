function h = rcosdesign_custom(beta, span, sps,type,debug_level)
%% Raised Cosine Function 

% implemented from Dreistein python code
%https://gist.github.com/Dreistein/8d546eab7236876882f08c0b487dad28

if type=="normal"
    delay = span * sps / 2;
    t = (-delay : delay) / sps; % Generates symmetric time vector
    h = sinc(t/sps) .* cos(pi*betap*t/sps) ./ (1 - (2*betap*t/sps).^2);
else 
    if type=="sqrt"
        % Create time vector
        delay = span * sps / 2;
        t = (-delay : delay) / sps; % Generates symmetric time vector
        
        % Initialize filter coefficients
        h = zeros(1, length(t));
        

        % --- Case 1: t = 0 ---
        idx1 = find(t == 0);
        if ~isempty(idx1)
            h(idx1) = -1 / (pi * sps) * (pi * (beta - 1) - 4 * beta);
        end
        
        % --- Case 2: |4 * beta * t| = 1 ---
        % These points cause singularities in the main formula
        idx2 = find(abs(abs(4 * beta * t) - 1) < sqrt(eps));
        
        if ~isempty(idx2)
            h(idx2) = 1 / (2 * pi * sps) * ( ...
                pi * (beta + 1) * sin(pi * (beta + 1) / (4 * beta)) ...
                - 4 * beta      * sin(pi * (beta - 1) / (4 * beta)) ...
                + pi * (beta - 1) * cos(pi * (beta - 1) / (4 * beta)) ...
            );
        end
        
        % --- Case 3: General Case (remaining points) ---
        % Create indices for all points that are NOT Case 1 or Case 2
        all_indices = 1:length(t);
        ignore_indices = [idx1, idx2];
        ind = setdiff(all_indices, ignore_indices);
        
        nind = t(ind);
        
        % Main SRRC formula
        numerator = -4 * beta / sps * (cos((1 + beta) * pi * nind) + ...
                    sin((1 - beta) * pi * nind) ./ (4 * beta * nind));
                
        denominator = pi * ((4 * beta * nind).^2 - 1);
        
        h(ind) = numerator ./ denominator;
    else
        error("Error:Type should be one of normal or sqrt.");
    end
end

% --- Normalize Filter Energy ---
h = h / sqrt(sum(h.^2));

if debug_level
    figure; stem(h); title(['Square Root Raised Cosine Filter (\beta = ' num2str(beta) ')']);
    grid on;
end
