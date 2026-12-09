function model = fp_fit_bleach_model(time_signal, signal, opts)
%FP_FIT_BLEACH_MODEL Fit a photobleaching curve to the 465 trace.
%
%   The model is fit over the WHOLE photometry recording (including the early
%   steep bleach that the analysis window discards) and later evaluated on each
%   analysis chunk. Fitting only inside the analysis window would let a slow
%   biological change be absorbed into F0.
%
%   opts.model_type     'biexp' (default), 'exp' or 'poly'
%   opts.poly_order     order used by 'poly' and by the fallback (default 2)
%   opts.fit_mask       logical mask of samples to fit (default: all finite)
%   opts.monotonic      hold the amplitudes at or above zero so the fitted F0
%                       can only decay (default true). Photobleaching is
%                       monotone; an unconstrained solve is free to answer with
%                       a pair of large cancelling amplitudes whose sum RISES,
%                       and such an F0 tracks slow signal structure instead of
%                       the bleach. Cannot be enforced on a polynomial.
%   opts.min_tau_ratio  require tau2 >= min_tau_ratio * tau1 (default 3). Two
%                       near-equal taus leave the two exponential columns
%                       collinear with each other, which is how the cancelling
%                       pair above gets in.
%   opts.max_tau_frac   require tau <= max_tau_frac * fit span (default 1).
%
%   The fitted curve is always checked for a rise and the result is reported in
%   model.monotonic_violation, in dF/F percent.

    if nargin < 3 || isempty(opts)
        opts = struct();
    end

    defaults = struct( ...
        'model_type', 'biexp', ...
        'poly_order', 2, ...
        'monotonic', true, ...
        'min_tau_ratio', 3, ...
        'max_tau_frac', 1);

    default_names = fieldnames(defaults);
    for i = 1:numel(default_names)
        if ~isfield(opts, default_names{i}) || isempty(opts.(default_names{i}))
            opts.(default_names{i}) = defaults.(default_names{i});
        end
    end

    time_signal = time_signal(:);
    signal = signal(:);

    if ~isfield(opts, 'fit_mask') || isempty(opts.fit_mask)
        fit_mask = isfinite(time_signal) & isfinite(signal);
    else
        fit_mask = opts.fit_mask(:) & isfinite(time_signal) & isfinite(signal);
    end

    if nnz(fit_mask) < 10
        error('Not enough valid samples to fit a bleach model (%d).', nnz(fit_mask));
    end

    t0 = time_signal(1);
    x = time_signal - t0;
    xf = x(fit_mask);
    yf = signal(fit_mask);
    span = max(xf) - min(xf);

    model = struct();
    model.t0 = t0;
    model.n_fit = nnz(fit_mask);
    model.fit_span_sec = span;
    model.monotonic = opts.monotonic;
    model.min_tau_ratio = opts.min_tau_ratio;
    model.max_tau_frac = opts.max_tau_frac;

    switch lower(opts.model_type)
        case {'biexp', 'exp'}
            n_terms = 2;
            if strcmpi(opts.model_type, 'exp')
                n_terms = 1;
            end

            % Start inside the bounds, or the objective is Inf everywhere the
            % search can reach from the seed and fminsearch never moves.
            tau_slow = max(min(span / 2, span * opts.max_tau_frac), 2);
            if n_terms == 2
                tau_fast = max(tau_slow / max(2 * opts.min_tau_ratio, 2), 1);
                p0 = log([tau_fast, tau_slow]);
            else
                p0 = log(max(min(span / 4, span * opts.max_tau_frac), 1));
            end

            objective = @(p) local_sse(p, xf, yf, span, opts);
            search_opts = optimset('MaxFunEvals', 4000, 'MaxIter', 4000, 'Display', 'off');
            [p_hat, ~, exit_flag] = fminsearch(objective, p0, search_opts);

            taus = exp(p_hat);
            coeffs = local_solve(taus, xf, yf, opts.monotonic);
            predicted = local_design(taus, x) * coeffs;

            if exit_flag > 0 && all(isfinite(coeffs)) && min(predicted) > 0
                model.type = lower(opts.model_type);
                model.taus = taus(:)';
                model.coeffs = coeffs(:);
                model.n_active_terms = nnz(coeffs(1:end - 1) > 0);
                model.predicted_range = [min(predicted) max(predicted)];
                model = local_check_rise(model, predicted, model.type, opts.monotonic);

                if opts.monotonic && model.n_active_terms == 0
                    warning(['Monotonic bleach fit kept no decaying term, so F0 is flat. ' ...
                             'The trace does not decay over the fit span — check for an LED ' ...
                             'warm-up rise and raise bleach_skip_initial_sec if that is it.']);
                end
                return;
            end

            warning(['Exponential bleach fit did not converge to a usable curve. ' ...
                     'Falling back to a degree-%d polynomial baseline.'], opts.poly_order);

        case 'poly'
            % handled below

        otherwise
            error('Unsupported bleach model "%s". Use "biexp", "exp" or "poly".', opts.model_type);
    end

    mu = [mean(xf), max(std(xf), eps)];
    poly_coeffs = polyfit((xf - mu(1)) / mu(2), yf, opts.poly_order);
    predicted = polyval(poly_coeffs, (x - mu(1)) / mu(2));

    if min(predicted) <= 0
        error('Fitted bleach baseline is not strictly positive; it cannot be used as F0.');
    end

    model.type = 'poly';
    model.poly_coeffs = poly_coeffs;
    model.poly_mu = mu;
    model.poly_order = opts.poly_order;
    model.predicted_range = [min(predicted) max(predicted)];
    model = local_check_rise(model, predicted, 'poly', opts.monotonic);
end

function design = local_design(taus, x)
    x = x(:);
    design = zeros(numel(x), numel(taus) + 1);
    for i = 1:numel(taus)
        design(:, i) = exp(-x / taus(i));
    end
    design(:, end) = 1;
end

function coeffs = local_solve(taus, x, y, monotonic)
    coeffs = local_fit_coeffs(local_design(taus, x), y, monotonic);
end

function coeffs = local_fit_coeffs(design, y, monotonic)
    if monotonic
        % Amplitudes and offset held at or above zero: a sum of decaying
        % exponentials with non-negative weights can only decrease.
        coeffs = lsqnonneg(design, y(:));
    else
        coeffs = design \ y(:);
    end
end

function sse = local_sse(p, x, y, span, opts)
    taus = exp(p);

    % Keep the search inside physically sensible time constants. The upper
    % bound matters: a tau far longer than the recording makes exp(-x/tau)
    % collinear with the constant term, which fits fine but means nothing.
    if any(~isfinite(taus)) || any(taus < 1) || any(taus > opts.max_tau_frac * span)
        sse = inf;
        return;
    end

    % The separation bound matters just as much. Two near-equal taus are
    % collinear with EACH OTHER, and the solve answers with an opposing pair
    % whose sum is a rise-then-fall curve, not a decay.
    if numel(taus) > 1
        sorted_taus = sort(taus);
        if sorted_taus(2) < opts.min_tau_ratio * sorted_taus(1)
            sse = inf;
            return;
        end
    end

    design = local_design(taus, x);
    if rcond(design' * design) < 1e-8
        sse = inf;
        return;
    end

    % Must match local_solve: otherwise the taus are chosen against a different
    % objective than the one that produces the final amplitudes.
    coeffs = local_fit_coeffs(design, y, opts.monotonic);
    resid = y(:) - design * coeffs;
    sse = resid' * resid;
end

function model = local_check_rise(model, predicted, model_type, monotonic)
%LOCAL_CHECK_RISE Record how far the fitted baseline climbs, if at all.
%   Measured against the lowest preceding value and reported in dF/F percent,
%   because that is the size of the artefact such a rise injects.

    predicted = predicted(:);
    rise = max(predicted - cummin(predicted));
    model.monotonic_violation = 100 * rise / median(predicted);

    if model.monotonic_violation <= 0.1
        return;
    end

    warning(['Fitted %s baseline rises by %.2f%% of F0 before falling again. A bleach ' ...
             'curve should only decay, so F0 is tracking slow signal structure here and ' ...
             'absolute dF/F levels are not comparable across the session.'], ...
             model_type, model.monotonic_violation);

    if monotonic && strcmp(model_type, 'poly')
        warning(['monotonic cannot be enforced on a polynomial baseline. Use "biexp" ' ...
                 'or "exp" if you need F0 to be monotone.']);
    end
end
