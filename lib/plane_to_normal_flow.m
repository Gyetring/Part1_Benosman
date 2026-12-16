function [vx, vy, valid, reason, info] = plane_to_normal_flow(pi_vec, sec_per_t_unit, px_per_xy_unit)
% PLANE_TO_NORMAL_FLOW Convert orthogonal plane parameters to normal flow (vx, vy).
%   Plane equation in scaled coordinates: nx*x_u + ny*y_u + nt*t_u + d = 0
%   => t_u = (-nx/nt)*x_u + (-ny/nt)*y_u + (-d/nt)
%   Convert slope to s/px: a = (-nx/nt) * sec_per_t_unit / px_per_xy_unit
%                          b = (-ny/nt) * sec_per_t_unit / px_per_xy_unit
%   Normal optical flow:   (vx, vy) = (a, b) / (a^2 + b^2)  [px/s]

    vx = NaN;
    vy = NaN;
    valid = false;
    reason = "";
    info = struct('a_s_per_px', NaN, 'b_s_per_px', NaN);

    if numel(pi_vec) ~= 4 || any(~isfinite(pi_vec))
        reason = "invalid_plane_params";
        return;
    end

    nx = pi_vec(1);
    ny = pi_vec(2);
    nt = pi_vec(3);
    if abs(nt) <= 1e-12
        reason = "vertical_plane_nt_zero";
        return;
    end

    a_unit = -nx / nt;
    b_unit = -ny / nt;
    scale_factor = sec_per_t_unit / px_per_xy_unit;
    a = a_unit * scale_factor;
    b = b_unit * scale_factor;
    info.a_s_per_px = a;
    info.b_s_per_px = b;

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
