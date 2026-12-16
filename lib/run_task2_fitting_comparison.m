function [tbl_results, tbl_pairwise] = run_task2_fitting_comparison(datasets, part2_splits)
% RUN_TASK2_FITTING_COMPARISON Run Part 1 Task 2:
%   Compare three plane-fitting objectives on the exact same 16 connected
%   neighboring events selected by Part 2:
%     Method 1: Orthogonal distance least squares (1 ms = 1 px)
%     Method 2: Timestamp prediction error OLS: t = a*x + b*y + c
%     Method 3: Timestamp prediction error OLS constrained through query event:
%               dt = a*dx + b*dy

    % Warm-up JIT
    fit_plane_orthogonal([0 0 0; 1 0 1; 0 1 1; 1 1 2]);
    fit_plane_ols([0;1;0;1], [0;0;1;1], [0;1e-3;1e-3;2e-3]);
    fit_plane_ols_origin([1;0;1], [0;1;1], [1e-3;1e-3;2e-3]);

    res_rows = {};
    pair_rows = {};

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
                gt = datasets.EMOTION.queries.velocity_normal_px_s(qid + 1, :);
            else
                gt = datasets.DVSFLOW16.queries.velocity_normal_px_s(qid + 1, :);
            end

            if picked < 16
                reason_p2 = "part2_not_16_neighbors:" + p2_status;
                res_rows(end+1, :) = {split_name, ds, "task2_fit1_orthogonal_1ms", qid, NaN, NaN, 0.0, reason_p2}; %#ok<AGROW>
                res_rows(end+1, :) = {split_name, ds, "task2_fit2_ols_free",       qid, NaN, NaN, 0.0, reason_p2}; %#ok<AGROW>
                res_rows(end+1, :) = {split_name, ds, "task2_fit3_ols_query",      qid, NaN, NaN, 0.0, reason_p2}; %#ok<AGROW>
                pair_rows(end+1, :) = {split_name, ds, qid, p2_status, picked, ...
                    gt(1), gt(2), NaN, NaN, NaN, NaN, NaN, NaN, ...
                    NaN, NaN, NaN, NaN, NaN, reason_p2, reason_p2, reason_p2}; %#ok<AGROW>
                continue;
            end

            sub = nb(nb.dataset == ds & nb.query_id == qid, :);
            sub = sortrows(sub, 'fit_order');
            dx = double(sub.dx_px);
            dy = double(sub.dy_px);
            dt_us = double(sub.dt_us);
            dt_ms = dt_us / 1000.0;
            dt_s  = dt_us * 1e-6;

            % Method 1: Orthogonal distance (1 ms = 1 px)
            t0 = tic;
            [pi1, ok1_p, r1] = fit_plane_orthogonal([dx, dy, dt_ms]);
            if ok1_p
                [vx1, vy1, ok1, r1] = plane_to_normal_flow(pi1, 1e-3, 1.0);
            else
                vx1 = NaN; vy1 = NaN; ok1 = false;
            end
            ms1 = toc(t0) * 1e3;

            % Method 2: OLS timestamp error (free intercept)
            t0 = tic;
            [vx2, vy2, ok2, r2] = fit_plane_ols(dx, dy, dt_s);
            ms2 = toc(t0) * 1e3;

            % Method 3: OLS timestamp error through query event (0,0,0)
            t0 = tic;
            [vx3, vy3, ok3, r3] = fit_plane_ols_origin(dx, dy, dt_s);
            ms3 = toc(t0) * 1e3;

            res_rows(end+1, :) = {split_name, ds, "task2_fit1_orthogonal_1ms", qid, vx1, vy1, ms1, r1}; %#ok<AGROW>
            res_rows(end+1, :) = {split_name, ds, "task2_fit2_ols_free",       qid, vx2, vy2, ms2, r2}; %#ok<AGROW>
            res_rows(end+1, :) = {split_name, ds, "task2_fit3_ols_query",      qid, vx3, vy3, ms3, r3}; %#ok<AGROW>

            err1 = NaN; err2 = NaN; err3 = NaN;
            diff12 = NaN; diff23 = NaN;
            if ok1, err1 = hypot(vx1 - gt(1), vy1 - gt(2)); end
            if ok2, err2 = hypot(vx2 - gt(1), vy2 - gt(2)); end
            if ok3, err3 = hypot(vx3 - gt(1), vy3 - gt(2)); end
            if ok1 && ok2, diff12 = hypot(vx1 - vx2, vy1 - vy2); end
            if ok2 && ok3, diff23 = hypot(vx2 - vx3, vy2 - vy3); end

            pair_rows(end+1, :) = {split_name, ds, qid, p2_status, picked, ...
                gt(1), gt(2), vx1, vy1, vx2, vy2, vx3, vy3, ...
                err1, err2, err3, diff12, diff23, r1, r2, r3}; %#ok<AGROW>
        end
    end

    tbl_results = cell2table(res_rows, 'VariableNames', { ...
        'split', 'dataset', 'setting', 'query_id', 'vx_px_s', 'vy_px_s', 'elapsed_ms', 'invalid_reason'});

    tbl_pairwise = cell2table(pair_rows, 'VariableNames', { ...
        'split', 'dataset', 'query_id', 'part2_status', 'picked', ...
        'gt_vx', 'gt_vy', 'fit1_vx', 'fit1_vy', 'fit2_vx', 'fit2_vy', 'fit3_vx', 'fit3_vy', ...
        'err_fit1_px_s', 'err_fit2_px_s', 'err_fit3_px_s', ...
        'diff_fit1_fit2_px_s', 'diff_fit2_fit3_px_s', ...
        'fit1_invalid_reason', 'fit2_invalid_reason', 'fit3_invalid_reason'});
end
