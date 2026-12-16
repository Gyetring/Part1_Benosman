function [vx, vy, valid, reason, info] = fit_plane_ols_origin(dx, dy, dt_s)
% FIT_PLANE_OLS_ORIGIN Fit dt = a*dx + b*dy passing through query event (0,0,0).
%   [vx, vy, valid, reason, info] = fit_plane_ols_origin(dx, dy, dt_s)
%
%   Inputs:
%     dx, dy - N x 1 double spatial offsets relative to query event (in pixels).
%     dt_s   - N x 1 double timestamp offsets relative to query event (in seconds).
%
%   Outputs:
%     vx, vy - Normal optical flow components in pixels/second (NaN if invalid).
%     valid  - logical flag indicating a unique plane and finite velocity.
%     reason - string describing invalidity if valid == false, else "".
%     info   - struct with theta = [a; b], cond_A, and residuals_s.

    vx = NaN;
    vy = NaN;
    valid = false;
    reason = "";
    info = struct('theta', nan(2,1), 'cond_A', NaN, 'residuals_s', []);

    dx = double(dx(:));
    dy = double(dy(:));
    dt_s = double(dt_s(:));
    n = numel(dx);
    if n < 2
        reason = "insufficient_events";
        return;
    end

    A = [dx, dy];
    s = svd(A);
    if numel(s) < 2 || s(2) <= 1e-12 * max(1.0, s(1))
        info.cond_A = Inf;
        reason = "rank_deficient_design_matrix";
        return;
    end
    info.cond_A = s(1) / s(2);

    theta = A \ dt_s;
    info.theta = theta;
    info.residuals_s = A * theta - dt_s;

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
