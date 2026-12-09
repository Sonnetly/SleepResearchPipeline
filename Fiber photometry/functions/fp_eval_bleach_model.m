function predicted = fp_eval_bleach_model(model, time_signal)
%FP_EVAL_BLEACH_MODEL Evaluate a bleach model produced by fp_fit_bleach_model.

    x = time_signal(:) - model.t0;

    switch model.type
        case {'biexp', 'exp'}
            design = zeros(numel(x), numel(model.taus) + 1);
            for i = 1:numel(model.taus)
                design(:, i) = exp(-x / model.taus(i));
            end
            design(:, end) = 1;
            predicted = design * model.coeffs;

        case 'poly'
            predicted = polyval(model.poly_coeffs, (x - model.poly_mu(1)) / model.poly_mu(2));

        otherwise
            error('Unknown bleach model type "%s".', model.type);
    end

    predicted = predicted(:);
end
