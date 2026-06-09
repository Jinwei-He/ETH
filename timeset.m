function t = timeset(tstart,tend,nstep,varargin)

% t = timeset(tstart,tend,nstep,'multiplier', 2.0, 'dt_max', 2, 'dt_min', 1E-5)

    fstr = {'dt_max', 'dt_min', 'multiplier'};

    default = [1 1 1];
    opt = struct(fstr{1}, default(1), ... % multiplier
                 fstr{2}, default(2), ... % dt_max
                 fstr{3}, default(3)); ... % dt_min
    opt = merge_options(opt, varargin{:});
    if opt.multiplier == 1
        t = linspace(tstart,tend,nstep);
    elseif opt.dt_max > opt.dt_min
        dt = generate_time_steps(tend-tstart, nstep-1, opt.dt_min, opt.dt_max);
        t = cumsum([0 dt]);
        if t(end)<tend-tstart, t(end) = tend-tstart; end
        t = t + tstart;
    end
end

function dt = generate_time_steps(tlen, n, t_min, t_max)
normalizer = 3*tlen/2/n;
if t_min<1
    x01 = log(t_min/normalizer); 
else 
    error('t_min>1. Need Check.');
end
if n*t_max < tlen
    error('dt_max too small.')
else
    x = linspace(x01,-x01*2,n);
    dt = sigmoid(x)*normalizer;
end
end

function s = sigmoid(x)
    if isreal(x)
        % Use numerically stable version for real numbers
        s = zeros(size(x));
        pos_idx = x >= 0;
        neg_idx = ~pos_idx;
        s(pos_idx) = 1 ./ (1 + exp(-x(pos_idx)));
        s(neg_idx) = exp(x(neg_idx)) ./ (1 + exp(x(neg_idx)));
    else
        % Direct formula for complex numbers
        s = 1 ./ (1 + exp(-x));
    end
end