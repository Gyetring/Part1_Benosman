function [tbl_results, tbl_diagnostics] = run_task3_units_origin_scale(datasets, part2_splits)
% RUN_TASK3_UNITS_ORIGIN_SCALE Run Part 1 Task 3:
%   Using Method 1 (orthogonal plane fit) and Part 2's 16 connected neighbors:
%   3a) Time units:
%       - Direct seconds (1 s/unit, 1 px/unit)
%       - Direct microseconds (1 us/unit, 1 px/unit)
%       - Unified 1 ms/unit rescaled from seconds & from microseconds
%   3b) Coordinate origin:
%       - Relative (dx, dy, dt_ms) vs absolute (x, y, t_ms) at 1 ms/unit (Method 1)
%       - Method 2 OLS with relative [dx, dy, 1] vs absolute [x, y, 1] & condition numbers
%   3c) Space-time scaling:
%       - 0.5 ms/unit, 1 px/unit
%       - 1.0 ms/unit, 1 px/unit
%       - 2.0 ms/unit, 1 px/unit
%       - 1.0 ms/unit, 2 px/unit (verify equivalence with 0.5 ms/unit, 1 px/unit)

    res_rows = {};
    diag_rows = {};

    setting_names = [ ...
        "task3_unit_seconds", ...
        "task3_unit_microseconds", ...
        "task3_unit_rescaled_1ms_from_s", ...
        "task3_unit_rescaled_1ms_from_us", ...
        "task3_origin_relative_1ms", ...
        "task3_origin_absolute_1ms", ...
        "task3_origin_ols_relative", ...
        "task3_origin_ols_absolute", ...
        "task3_scale_0p5ms_1px", ...
        "task3_scale_1ms_1px", ...
        "task3_scale_2ms_1px", ...
        "task3_scale_1ms_2px" ...
    ];

    for si = 1:numel(part2_splits)
        sp = part2_splits{si};
        split_name = sp.split;
        st = sp.status_tbl;
        nb = sp.neighbors_tbl;

        for r = 1:height(st)
            ds = st.dataset(r);
            qid = double(st.query_id(r));
            picked = double(st.picked(r));
            p2_status = st.status(r);

            if ds == "E-MOTION"
                S = datasets.EMOTION;
            else
                S = datasets.DVSFLOW16;
            end
            qi = qid + 1;
            gt = S.queries.velocity_normal_px_s(qi, :);
            xq = double(S.queries.xy(qi, 1));
            yq = double(S.queries.xy(qi, 2));
            tq_us = double(S.queries.t_us(qi));

            if picked < 16
                reason_p2 = "part2_not_16_neighbors:" + p2_status;
                for s_i = 1:numel(setting_names)
                    res_rows(end+1, :) = {split_name, ds, setting_names(s_i), qid, NaN, NaN, 0.0, reason_p2}; %#ok<AGROW>
                end
                diag_rows(end+1, :) = {split_name, ds, qid, p2_status, picked, gt(1), gt(2), ...
                    NaN, NaN, NaN, NaN, NaN, NaN, NaN, ...
                    NaN, NaN, NaN, NaN, NaN, NaN}; %#ok<AGROW>
                continue;
            end

            sub = nb(nb.dataset == ds & nb.query_id == qid, :);
            sub = sortrows(sub, 'fit_order');
            dx = double(sub.dx_px);
            dy = double(sub.dy_px);
            dt_us = double(sub.dt_us);
            dt_s = dt_us * 1e-6;
            dt_ms = dt_us * 1e-3;

            % Raw (absolute) coordinates: add back query event values
            x_abs = xq + dx;
            y_abs = yq + dy;
            t_abs_us = tq_us + dt_us;
            t_abs_s  = t_abs_us * 1e-6;
            t_abs_ms = t_abs_us * 1e-3;

            % --- 3a. Time units ---
            [v_s,   ms_s,   r_s]   = run_orth([dx, dy, dt_s],         1.0,  1.0);
            [v_us,  ms_us,  r_us]  = run_orth([dx, dy, dt_us],        1e-6, 1.0);
            [v_ms1, ms_ms1, r_ms1] = run_orth([dx, dy, dt_s * 1e3],   1e-3, 1.0);
            [v_ms2, ms_ms2, r_ms2] = run_orth([dx, dy, dt_us * 1e-3], 1e-3, 1.0);

            % --- 3b. Coordinate origin ---
            [v_rel, ms_rel, r_rel] = run_orth([dx, dy, dt_ms],          1e-3, 1.0);
            [v_abs, ms_abs, r_abs] = run_orth([x_abs, y_abs, t_abs_ms], 1e-3, 1.0);

            t0 = tic;
            [vx_or, vy_or, ~, r_or, info_or] = fit_plane_ols(dx, dy, dt_s);
            ms_or = toc(t0) * 1e3;
            v_ols_rel = [vx_or, vy_or];

            t0 = tic;
            [vx_oa, vy_oa, ~, r_oa, info_oa] = fit_plane_ols(x_abs, y_abs, t_abs_s);
            ms_oa = toc(t0) * 1e3;
            v_ols_abs = [vx_oa, vy_oa];

            % --- 3c. Space-time scaling ---
            [v_05,  ms_05,  r_05]  = run_orth([dx, dy, dt_ms / 0.5],     0.5e-3, 1.0);
            [v_1,   ms_1,   r_1]   = run_orth([dx, dy, dt_ms / 1.0],     1.0e-3, 1.0);
            [v_2,   ms_2,   r_2]   = run_orth([dx, dy, dt_ms / 2.0],     2.0e-3, 1.0);
            [v_1_2, ms_1_2, r_1_2] = run_orth([dx/2.0, dy/2.0, dt_ms],   1.0e-3, 2.0);

            % Record all 12 standardized per-query rows
            entries = { ...
                "task3_unit_seconds",              v_s,       ms_s,   r_s; ...
                "task3_unit_microseconds",         v_us,      ms_us,  r_us; ...
                "task3_unit_rescaled_1ms_from_s",  v_ms1,     ms_ms1, r_ms1; ...
                "task3_unit_rescaled_1ms_from_us", v_ms2,     ms_ms2, r_ms2; ...
                "task3_origin_relative_1ms",       v_rel,     ms_rel, r_rel; ...
                "task3_origin_absolute_1ms",       v_abs,     ms_abs, r_abs; ...
                "task3_origin_ols_relative",       v_ols_rel, ms_or,  r_or; ...
                "task3_origin_ols_absolute",       v_ols_abs, ms_oa,  r_oa; ...
                "task3_scale_0p5ms_1px",           v_05,      ms_05,  r_05; ...
                "task3_scale_1ms_1px",             v_1,       ms_1,   r_1; ...
                "task3_scale_2ms_1px",             v_2,       ms_2,   r_2; ...
                "task3_scale_1ms_2px",             v_1_2,     ms_1_2, r_1_2 ...
            };
            for e_i = 1:size(entries, 1)
                vv = entries{e_i, 2};
                res_rows(end+1, :) = {split_name, ds, entries{e_i,1}, qid, vv(1), vv(2), entries{e_i,3}, entries{e_i,4}}; %#ok<AGROW>
            end

            % Diagnostics row
            diag_rows(end+1, :) = { ... %#ok<AGROW>
                split_name, ds, qid, p2_status, picked, gt(1), gt(2), ...
                vec_diff(v_s, v_us), ...
                vec_diff(v_ms1, v_ms2), ...
                vec_diff(v_rel, v_abs), ...
                vec_diff(v_ols_rel, v_ols_abs), ...
                info_or.cond_A, ...
                info_oa.cond_A, ...
                vec_diff(v_05, v_1_2), ...
                vec_diff(v_s, gt), ...
                vec_diff(v_us, gt), ...
                vec_diff(v_05, gt), ...
                vec_diff(v_1, gt), ...
                vec_diff(v_2, gt), ...
                vec_diff(v_1_2, gt) ...
            };
        end
    end

    tbl_results = cell2table(res_rows, 'VariableNames', { ...
        'split', 'dataset', 'setting', 'query_id', 'vx_px_s', 'vy_px_s', 'elapsed_ms', 'invalid_reason'});

    tbl_diagnostics = cell2table(diag_rows, 'VariableNames', { ...
        'split', 'dataset', 'query_id', 'part2_status', 'picked', 'gt_vx', 'gt_vy', ...
        'diff_sec_vs_us', 'diff_rescaled_1ms_check', 'diff_origin_m1_rel_vs_abs', ...
        'diff_origin_ols_rel_vs_abs', 'cond_ols_relative', 'cond_ols_absolute', ...
        'diff_scale_0p5ms1px_vs_1ms2px', ...
        'err_unit_seconds', 'err_unit_microseconds', ...
        'err_scale_0p5ms_1px', 'err_scale_1ms_1px', 'err_scale_2ms_1px', 'err_scale_1ms_2px'});
end

function [v, elapsed_ms, reason] = run_orth(P, sec_per_t_unit, px_per_xy_unit)
    t0 = tic;
    v = [NaN, NaN];
    [pi_vec, ok_p, reason] = fit_plane_orthogonal(P);
    if ok_p
        [vx, vy, ok_f, reason] = plane_to_normal_flow(pi_vec, sec_per_t_unit, px_per_xy_unit);
        if ok_f
            v = [vx, vy];
        end
    end
    elapsed_ms = toc(t0) * 1e3;
end

function d = vec_diff(a, b)
    if all(isfinite(a)) && all(isfinite(b))
        d = hypot(a(1) - b(1), a(2) - b(2));
    else
        d = NaN;
    end
end
