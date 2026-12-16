function [pi_vec, valid, reason, info] = fit_plane_orthogonal(P)
% FIT_PLANE_ORTHOGONAL Fit a 3D plane minimizing sum of squared orthogonal distances.
%   [pi_vec, valid, reason, info] = fit_plane_orthogonal(P)
%
%   Input:
%     P      - N x 3 double matrix of [x, y, tau] coordinates (in scaled units).
%
%   Outputs:
%     pi_vec - 4 x 1 vector [nx; ny; nt; d] with ||[nx; ny; nt]||_2 = 1 and
%              canonical orientation (nt > 0, or first nonzero component > 0),
%              representing the plane nx*x + ny*y + nt*tau + d = 0.
%     valid  - logical flag indicating a unique, non-degenerate plane fit.
%     reason - string describing invalidity if valid == false, else "".
%     info   - struct with singular values and centroid.

    pi_vec = nan(4, 1);
    valid = false;
    reason = "";
    info = struct('singular_values', nan(3,1), 'centroid', nan(1,3));

    if size(P, 2) ~= 3 || size(P, 1) < 3
        reason = "insufficient_events";
        return;
    end
    if any(~isfinite(P(:)))
        reason = "non_finite_input";
        return;
    end

    mu = mean(P, 1);
    Pc = P - mu;
    [~, S, V] = svd(Pc, 'econ');
    s = diag(S);
    if numel(s) < 3
        reason = "non_unique_plane";
        return;
    end
    info.singular_values = s(1:3);
    info.centroid = mu;

    % Plane is unique iff the smallest singular value is strictly smaller than the second.
    tol = 1e-12 * max(1.0, s(1));
    if s(2) <= tol || (s(2) - s(3)) <= tol
        reason = "non_unique_plane";
        return;
    end

    n = V(:, 3);
    n_norm = norm(n);
    if n_norm <= 0 || ~isfinite(n_norm)
        reason = "non_unique_plane";
        return;
    end
    n = n / n_norm;

    % Canonical sign convention for unit normal vector before comparison
    if n(3) < 0 || (n(3) == 0 && (n(1) < 0 || (n(1) == 0 && n(2) < 0)))
        n = -n;
    end

    d = -dot(n, mu.');
    pi_vec = [n; d];
    valid = true;
end
