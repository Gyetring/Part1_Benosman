function [vx, vy, elapsed_ms, reason, meta] = benosman_estimate(clip, xq, yq, tq_us, pq, cfg)
% BENOSMAN_ESTIMATE Estimate normal optical flow for a single query event
% using Benosman et al. (2014) local plane fitting.
%
%   cfg fields:
%     r_xy              - spatial half-width in pixels (1 for 3x3, 2 for 5x5)
%     dt_us             - temporal half-width in microseconds (1000 or 5000)
%     sec_per_t_unit    - time axis scaling in seconds/unit (1e-3 for 1 ms/px)
%     do_iterative      - true for iterative outlier rejection, false to keep all
%     th_dist           - orthogonal distance threshold in scaled units
%     th_conv           - convergence threshold on ||pi_k - pi_{k-1}||_2 (1e-5)
%     max_iter          - maximum refinement iterations (default 100)
%     min_unique_pixels - minimum distinct (x,y) pixels required (default 6)

    t_start = tic;

    vx = NaN;
    vy = NaN;
    reason = "";
    meta = struct( ...
        'n_initial_events', 0, ...
        'n_initial_unique_pixels', 0, ...
        'n_final_events', 0, ...
        'n_final_unique_pixels', 0, ...
        'n_iterations', 0, ...
        'converged', true, ...
        'pi_vec', nan(4,1));

    % Fast binary-search slice on sorted clip.t_us for [tq_us - dt_us, tq_us + dt_us]
    t_lo = int64(tq_us) - int64(cfg.dt_us);
    t_hi = int64(tq_us) + int64(cfg.dt_us);
    i_lo = lower_bound_i64(clip.t_us, t_lo);
    i_hi = upper_bound_i64(clip.t_us, t_hi);

    if i_lo > i_hi
        reason = "insufficient_events";
        elapsed_ms = toc(t_start) * 1e3;
        return;
    end

    % Spatial + polarity filtering within the temporal slice
    xs = clip.x(i_lo:i_hi);
    ys = clip.y(i_lo:i_hi);
    ps = clip.polarity(i_lo:i_hi);

    x_lo = xq - cfg.r_xy;
    x_hi = xq + cfg.r_xy;
    y_lo = yq - cfg.r_xy;
    y_hi = yq + cfg.r_xy;

    mask = (ps == uint8(pq)) & ...
           (double(xs) >= x_lo) & (double(xs) <= x_hi) & ...
           (double(ys) >= y_lo) & (double(ys) <= y_hi);

    n_init = sum(mask);
    meta.n_initial_events = n_init;
    if n_init == 0
        reason = "insufficient_events";
        elapsed_ms = toc(t_start) * 1e3;
        return;
    end

    ts = clip.t_us(i_lo:i_hi);
    dx = double(xs(mask))' - double(xq);
    dy = double(ys(mask))' - double(yq);
    dt_unit = (double(ts(mask))' - double(tq_us)) * 1e-6 / cfg.sec_per_t_unit;
    P = [dx, dy, dt_unit];

    % Count initial unique pixels (using linear encoding for speed)
    meta.n_initial_unique_pixels = count_unique_xy(dx, dy);

    if n_init < 3
        reason = "insufficient_events";
        elapsed_ms = toc(t_start) * 1e3;
        return;
    end

    [pi_vec, ok_plane, plane_reason] = fit_plane_orthogonal(P);
    if ~ok_plane
        reason = plane_reason;
        elapsed_ms = toc(t_start) * 1e3;
        return;
    end

    % Iterative outlier rejection (Benosman Algorithm 1)
    if cfg.do_iterative
        max_iter = cfg.max_iter;
        for it = 1:max_iter
            dists = abs(P * pi_vec(1:3) + pi_vec(4));
            keep = dists <= cfg.th_dist;
            if all(keep)
                meta.n_iterations = it;
                break;
            end
            if sum(keep) < 3
                meta.n_iterations = it;
                meta.n_final_events = sum(keep);
                meta.n_final_unique_pixels = count_unique_xy(P(keep,1), P(keep,2));
                reason = "insufficient_events_after_pruning";
                elapsed_ms = toc(t_start) * 1e3;
                return;
            end
            P = P(keep, :);
            [pi_new, ok_new, new_reason] = fit_plane_orthogonal(P);
            if ~ok_new
                meta.n_iterations = it;
                meta.n_final_events = size(P, 1);
                meta.n_final_unique_pixels = count_unique_xy(P(:,1), P(:,2));
                reason = new_reason + "_after_pruning";
                elapsed_ms = toc(t_start) * 1e3;
                return;
            end
            % Unify normal orientation before computing parameter difference norm
            if dot(pi_new(1:3), pi_vec(1:3)) < 0
                pi_new = -pi_new;
            end
            diff_norm = norm(pi_new - pi_vec);
            pi_vec = pi_new;
            meta.n_iterations = it;
            if diff_norm <= cfg.th_conv
                break;
            end
            if it == max_iter
                meta.converged = false;
            end
        end
    end

    meta.n_final_events = size(P, 1);
    meta.n_final_unique_pixels = count_unique_xy(P(:,1), P(:,2));
    meta.pi_vec = pi_vec;

    if meta.n_final_unique_pixels < cfg.min_unique_pixels
        reason = "insufficient_unique_pixels";
        elapsed_ms = toc(t_start) * 1e3;
        return;
    end

    [vx, vy, ok_flow, flow_reason] = plane_to_normal_flow(pi_vec, cfg.sec_per_t_unit, 1.0);
    if ~ok_flow
        vx = NaN;
        vy = NaN;
        reason = flow_reason;
    end

    elapsed_ms = toc(t_start) * 1e3;
end

function n_uniq = count_unique_xy(dx, dy)
    if isempty(dx)
        n_uniq = 0;
        return;
    end
    % dx, dy are small integer pixel offsets in [-2, 2] -> fast linear hash
    codes = dx * 10000 + dy;
    n_uniq = numel(unique(codes));
end

function idx = lower_bound_i64(arr, val)
    lo = 1;
    hi = numel(arr) + 1;
    while lo < hi
        mid = floor((lo + hi) / 2);
        if arr(mid) < val
            lo = mid + 1;
        else
            hi = mid;
        end
    end
    idx = lo;
end

function idx = upper_bound_i64(arr, val)
    lo = 1;
    hi = numel(arr) + 1;
    while lo < hi
        mid = floor((lo + hi) / 2);
        if arr(mid) <= val
            lo = mid + 1;
        else
            hi = mid;
        end
    end
    idx = lo - 1;
end
