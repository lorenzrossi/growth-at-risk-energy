function setDynamicYLim(data, padding_factor)
    if nargin < 2
        padding_factor = 0.1; % 10% padding by default
    end
    
    % Handle complex values by taking real part
    if ~isreal(data)
        data = real(data);
        warning('Complex values detected in y-axis data. Using real part only.');
    end
    
    % Remove NaN and Inf values
    data = data(~isnan(data) & ~isinf(data));
    
    if ~isempty(data)
        y_min = min(data);
        y_max = max(data);
        y_range = y_max - y_min;
        y_padding = padding_factor * y_range;
        ylim([y_min - y_padding, y_max + y_padding])
    else
        warning('No valid data for y-axis limits. Using default range.');
        ylim([-1, 1])
    end
end

