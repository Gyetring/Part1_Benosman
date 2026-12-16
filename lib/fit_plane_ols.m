function [vx, vy, valid, reason, info] = fit_plane_ols(x, y, t_s)
% FIT_PLANE_OLS Fit t = a*x + b*y + c minimizing sum of squared time residuals.
%   [vx, vy, valid, reason, info] = fit_plane_ols(x, y, t_s)
%
%   Inputs:
%     x, y   - N x 1 double spatial coordinates (in pixels).
%     t_s    - N x 1 double timestamps (in seconds).
%
%   Outputs:
%     vx, vy - Normal optical flow components in pixels/second (NaN if invalid).
%     valid  - logical flag indicating a unique plane and finite velocity.
%     reason - string describing invalidity if valid == false, else "".
%     info   - struct with theta = [a; b; c], cond_A, and residuals_s.

    vx = NaN;
    vy = NaN;
    valid = false;
    reason = "";
    info = struct('theta', nan(3,1), 'cond_A', NaN, 'residuals_s', []);

    x = double(x(:));
    y = double(y(:));
    t_s = double(t_s(:));
    n = numel(x);
    if n < 3
        reason = "insufficient_events";
        return;
    end

    A = [x, y, ones(n, 1)];
    s = svd(A);
    if numel(s) < 3 || s(3) <= 1e-12 * max(1.0, s(1))
        info.cond_A = Inf;
        reason = "rank_deficient_design_matrix";
        return;
    end
    info.cond_A = s(1) / s(3);

    theta = A \ t_s;
    info.theta = theta;
    info.residuals_s = A * theta - t_s;

    a = theta(1);
    b = theta(2);
    denom = a^2 + b^2;
    if ~isfinite(denom) || denom <= 1e-24
        reason = "zero_slope_infinite_speed";
        return;
    end

    vx = a / denom;
    vy = b / denom;
    if ~isfinite(vx) || ~isfinite(vy)
        vx = NaN;
        vy = NaN;
        reason = "non_finite_velocity";
        return;
    end
    valid = true;
end
