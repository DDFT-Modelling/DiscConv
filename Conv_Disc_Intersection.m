%% ------------------------------------------------------------------------------------ %%
%              Newtoninan potential at the intersection of B[0;ε] and B[x;1]
%
% Author:  Andrés Miniguano-Trujillo
% Date:    20/12/2026
% Version: 2.0.0
%% ------------------------------------------------------------------------------------ %%

function E = Conv_Disc_Intersection(a, epsilon, asymp)
    % Stable E(a; epsilon) for small epsilon, with a in [0, +inf).
    %
    %   E = Conv_Disc_Intersection(a, epsilon)
    %   E = Conv_Disc_Intersection(a, epsilon, asymp)
    %
    %   a       : scalar or array (double), radial variable
    %   epsilon : scalar (double), small parameter, typically < 0.5
    %   asymp   : logical, if true the transition region uses the asymptotic expansion 
    %             E_expansion (recommended for epsilon < 1e-6)
    %
    % NOTE: Uses polylog(2, z) from the Symbolic Math Toolbox. If unavailable, replace Li_2() 
    %       below with your own numerical dilogarithm implementation.
    %
    % MATLAB counterpart of Conv_Intersection.py (v2.0.0). See the Python files for full 
    % documentation and derivation.

    if nargin < 3
        asymp = false;
    end

    a       = double(a);
    epsilon = double(epsilon);

    if numel(epsilon) ~= 1
        error('epsilon must be a scalar.');
    end

    % --- Regime masks (disjoint, exhaustive on [0, +inf)) ---
    mask_inner  = (a <= 1.0 - epsilon);
    mask_outer  = (a >= 1.0 + epsilon);
    mask_middle = ~(mask_inner | mask_outer);

    % Default E = 0 covers mask_outer by default
    E = zeros(size(a));

    % --- Regime 1: a ∈ [0, 1-ε]  →  ε²(log ε² - 1) ---
    if any(mask_inner(:))
        % Stable: epsilon^2 (2 log epsilon - 1)
        E(mask_inner) = (epsilon * epsilon) * (2.0 * log(epsilon) - 1.0);
    end

    % Regime 2: a ∈ (1-ε, 1+ε)
    if any(mask_middle(:))
        if asymp
            % Map a to lambda in [0, 1] and use the asymptotic expansion.
            % E_expansion returns 4E (see its docstring).
            lam = (a(mask_middle) - (1.0 - epsilon)) / (2.0 * epsilon);
            lam = max(min(lam, 1.0), 0.0);
            E(mask_middle) = E_expansion(lam, epsilon);
        else
            % Exact branch (fully vectorised)
            a_m   = a(mask_middle);
            phi   = phi_mat(a_m, epsilon, true);
            coeff = (pi - phi) .* (epsilon * epsilon) .* (2.0 * log(epsilon) - 1.0) / pi;
            E(mask_middle) = coeff + 8.0 * F_mat(a_m, epsilon);
        end
    end

    % --- Final 1/4 scaling ----------------------------------------------
    E = 0.25 * E;
end

%plot(Conv_Disc_Intersection( [0, 0.5, 0.95:0.001:1.05, 1.1, 1.5, 2], 0.05, false))

% ========================================================================
% Helper functions (local to this file)
% ========================================================================

function val = isclose(x, y, th)
    % Vectorised equivalent of numpy.isclose(x, y, atol=th, rtol=th).
    val = abs(x - y) <= th + th * abs(y);
end

function phi = phi_mat(a, epsilon, safe)
    % Intersection angle φ(a;ε) ∈ [0,π]:
    %     φ_ε(a) = arccos ( (1 - a² - ε²)/(2aε) ).
    %
    % phi_mat(a, epsilon)        uses the safe atan2-based formula.
    % phi_mat(a, epsilon, false) uses the direct arccos-based formula.
    %
    % Special cases are applied at the endpoints a = 1 ± ε and at a² = 1 ± ε².

    if nargin < 3
        safe = true;
    end

    th = 1e-13;        % threshold for "equality"

    a   = double(a);
    phi = zeros(size(a));

    if safe
        % Safe computation via atan2(sqrt(S^2), C):
        %   C   = 2 a epsilon cos(phi) = 1 - a^2 + epsilon^2
        %   S^2 = (2 a epsilon)^2 - C^2
        % Written using delta = a - 1 to avoid cancellation near a = 1:
        %   C   = -(delta (2 + delta) + epsilon^2)
        %   S^2 = (a + epsilon - 1)(a + epsilon + 1)
        %         (1 - a + epsilon)(1 + a - epsilon)
        delta = a - 1.0;
        C     = -(delta .* (2.0 + delta) + (epsilon * epsilon));

        ap = a + epsilon;
        am = a - epsilon;
        S2 = (ap - 1.0) .* (ap + 1.0) .* (1.0 - am) .* (1.0 + am);
        S2 = max(S2, 0.0);

        phi = atan2(sqrt(S2), C);
    else
        % Direct arccos (may lose accuracy near the endpoints)
        cos_val = (1.0 - a .* a - epsilon * epsilon) ./ (2.0 * a * epsilon);
        cos_val = min(max(cos_val, -1.0), 1.0);
        cos_val(isnan(cos_val)) = 1.0;
        phi = acos(cos_val);
    end

    % Special cases (each overwrites `out` at affected entries only)
    m = cell(1, 5);
    m{1} = (a == 1.0);
    m{2} = (a == 1.0 - epsilon);
    m{3} = (a == 1.0 + epsilon);
    m{4} = isclose(a .* a, 1.0 - epsilon * epsilon, th);
    m{5} = isclose(a .* a, 1.0 + epsilon * epsilon, th);

    if any(m{1}(:))
        % cos φ = -ε/2
        phi(m{1}) = acos(-0.5 * epsilon);
    end
    if any(m{2}(:))
        % cos φ = 1
        phi(m{2}) = 0.0;
    end
    if any(m{3}(:))
        % cos φ = -1
        phi(m{3}) = pi;
    end
    if any(m{4}(:))
        % cos φ = 0
        phi(m{4}) = 0.5 * pi;
    end
    if any(m{5}(:))
        % cos φ = -ε/sqrt(1 + ε²)
        phi(m{5}) = atan(epsilon) + 0.5 * pi;
    end
end

function out = F_mat(a, epsilon)
    % Auxiliary function F_ε(a, φ(a;ε)), for a ∈ (1-ε, 1+ε).
    %
    %   ψ = arccos( (1/2) sqrt(δ / a) ),   δ = ε²- (a - 1)²
    %
    %   F = (1 / (8 pi)) (G(a, ψ) - G_end(a))
    %
    % with G_end(a) =  pi (1 - a²)  if a < 1,
    %                 -2 pi log(a)  if a > 1.
    %
    % Endpoints a = 1 ± ε return F = 0 exactly.

    th = 1e-13;        % threshold for "equality"

    a   = double(a);
    out = zeros(size(a));

    % Endpoint mask: F = 0 exactly at the interval ends
    m_end  = isclose(a, 1.0 - epsilon, th) | isclose(a, 1.0 + epsilon, th);
    m_bulk = ~m_end;

    % Endpoints: F = 0 exactly (leave `out` at zero)
    if ~any(m_bulk(:))
        return;
    end

    % If there are interior points, we proceed:

    % δ = epsilon^2 - (a - 1)^2, factored to expose a - 1
    delta = (epsilon - (a - 1.0)) .* (epsilon + (a - 1.0));

    a_int     = a(m_bulk);
    delta_int = delta(m_bulk);

    % Mask for the centre a = 1 (where arc_psi = epsilon/2 exactly)
    m_centre = isclose(a_int, 1.0, th);

    % Round-off guard at exact endpoints
    delta_int = max(delta_int, 0.0);

    % ψ in the bulk: arccos(½ √(δ/a)), well-conditioned for argument ≤ ½
    arc_psi = 0.5 * sqrt(delta_int ./ a_int);
    if any(m_centre(:))
        arc_psi(m_centre) = 0.5 * epsilon;
    end

    psi_int = acos(arc_psi);

    % G_end: continuous at a = 1 (both branches give 0 there)
    G_end = zeros(size(a_int));
    mask_lt1 = a_int < 1.0;
    if any(mask_lt1(:))
        G_end(mask_lt1) = pi * (1.0 - a_int(mask_lt1).^2);
    end
    if any(~mask_lt1(:))
        G_end(~mask_lt1) = -2.0 * pi * log(a_int(~mask_lt1));
    end

    % Assemble F
    out(m_bulk) = 0.125 * (G_mat(a_int, psi_int) - G_end) / pi;
end

function G = G_mat(a, phi)
    %  Continuous function G(a;ϕ) for ϕ ∈ [0,π] and  a ∈ (1-ε, 1+ε):
    %        
    %            G(a;ϕ) = 2 Im( Li_2 (-a e^{2iϕ}) )
    %                        + (1-a²) [2ϕ - Arg(1 + a e^{2iϕ}) ]  + a[2 - log((a-1)^2 + 4a cos² ϕ) ] sin(2ϕ)
    %        
    %
    % where Arg(1 + a e^{2 i ϕ}) is the continuous branch of arctan( a sin(2 ϕ) / (1 + a cos(2 ϕ)) ).
    %
    % Special cases handle the dilog branch cut and degenerate angles.

    th = 1e-13;        % threshold for "equality"

    % Broadcast scalar/array combinations (as in numpy.broadcast_arrays)
    if isscalar(a) && ~isscalar(phi)
        a = a * ones(size(phi));
    elseif isscalar(phi) && ~isscalar(a)
        phi = phi * ones(size(a));
    end

    a   = double(a);
    phi = double(phi);
    out = zeros(size(a));

    % Angular quantities with exact overrides at the special angles
    cosphi  = cos(phi);
    cos2phi = cos(2.0 * phi);
    sin2phi = sin(2.0 * phi);

    m_2phi_pi = isclose(2.0 * phi, pi, th);   % phi ~ pi/2
    m_phi_0   = isclose(phi, 0.0, th);        % phi ~ 0

    cosphi(m_2phi_pi)  = 0.0;  cos2phi(m_2phi_pi) = -1.0;  sin2phi(m_2phi_pi) = 0.0;
    cosphi(m_phi_0)    = 1.0;  cos2phi(m_phi_0)   =  1.0;  sin2phi(m_phi_0)   = 0.0;

    % Masks, in priority order
    m_a1     = isclose(a, 1.0, th);
    m_phi0   = m_phi_0;
    m_cosph0 = isclose(cosphi, 0.0, th);

    % Case A: a ~ 1, cos(ϕ) != 0
    m_A      = m_a1 & ~m_cosph0;
    % Degenerate: a ~ 1 and cos(ϕ) ~ 0
    m_A_zero = m_a1 &  m_cosph0;

    % Case B: a > 1 and 4 ϕ ~ 2 α + π
    alpha    = zeros(size(a));
    mask_gt1 = (a > 1.0);
    if any(mask_gt1(:))
        alpha(mask_gt1) = asin(1.0 ./ a(mask_gt1));
    end
    m_B = mask_gt1 & ~m_a1 & isclose(4.0 * phi, 2.0 * alpha + pi, th);

    % Case C: ϕ ~ 0 (any a, excluding a ~ 1)
    m_C = m_phi0 & ~m_a1;

    % Case D: general
    m_D = ~(m_A | m_A_zero | m_B | m_C);

    % a ~ 1, cos(ϕ) ~ 0: G = 0
    out(m_A_zero) = 0.0;



    % Case A: a ~ 1, cos(ϕ) != 0
    %   G = 2 Im Li(-e^{2 i phi}) + 2 (1 - log(2 |cos phi|)) sin(2 phi)
    if any(m_A(:))
        z_A = -exp(2j * phi(m_A));
        G_A = 2.0 * imag(Li_2(z_A));
        G_A = G_A + 2.0 * (1.0 - log(2.0 * abs(cosphi(m_A)))) .* sin2phi(m_A);
        out(m_A) = G_A;
    end

    % Case C: phi ~ 0 -> G = 0
    out(m_C) = 0.0;

    % Case B: a > 1, 4 phi ~ 2 alpha + pi
    %   G = 2 Im Li(z) + (1-a²)α + (2 - log(a²-1))√(a²-1)
    if any(m_B(:))
        a_B     = a(m_B);
        phi_B   = phi(m_B);
        alpha_B = alpha(m_B);

        z_B = -a_B .* exp(2j * phi_B);
        T1  = 2.0 * imag(Li_2(z_B));
        T2  = (1.0 - a_B.^2) .* alpha_B;
        T3  = (2.0 - log(a_B.^2 - 1.0)) .* sqrt(a_B.^2 - 1.0);
        out(m_B) = T1 + T2 + T3;
    end

    % Case D: general
    %   T1 = 2 Im Li(-a e^{2 i phi})
    %   T2 = (1 - a^2) (2 phi - Arg(1 + a e^{2 i phi}))
    %   T3 = a (2 - log((a - 1)^2 + 4 a cos^2 phi)) sin(2 phi)
    %        zeroed when sin(2 phi) ~ 0
    if any(m_D(:))
        a_D      = a(m_D);
        phi_D    = phi(m_D);
        cosphi_D = cosphi(m_D);
        sin2phi_D = sin2phi(m_D);

        z_D = -a_D .* exp(2j * phi_D);
        T1  = 2.0 * imag(Li_2(z_D));

        ang = angle(1.0 - z_D);
        T2  = (1.0 - a_D.^2) .* (2.0 * phi_D - ang);

        l_a = (a_D - 1.0).^2 + 4.0 * a_D .* (cosphi_D.^2);
        T3  = a_D .* (2.0 - log(l_a)) .* sin2phi_D;
        T3(isclose(sin2phi_D, 0.0, th)) = 0.0;

        out(m_D) = T1 + T2 + T3;
    end

    G = out;
end


function result = E_expansion(lambda, epsilon)
    % Asymptotic expansion of 4 E_ε, in terms of
    %     λ = (a - (1 - ε)) / (2 ε) in [0, 1].
    %
    % Returns 4 E_ε(λ). Multiply by 0.25 outside to get E.
    %
    % Branch 1: λ ~= 1/2 (general expansion)
    % Branch 2: λ = 1/2  (exact special case, avoids 0/0 cancellations)

    th = 1e-14;

    lambda  = double(lambda);
    epsilon = double(epsilon);

    % Auxiliary functions
    g_0 = acos(2.0 * lambda - 1.0);
    g_1 = sqrt(lambda .* (1.0 - lambda));

    beta  = 1.0 - 2.0 * lambda;
    omega = acos(abs(beta));

    h_1 = beta .* g_1 / (4.0 * pi);
    h_2 = (beta / (4.0 * pi)) .* (abs(beta) .* omega - 3.0 * g_1);

    % Common terms
    log_eps = log(epsilon);
    eps2 = epsilon * epsilon;
    eps3 = eps2 * epsilon;

    % Branch 1: lambda ~= 1/2
    branch_1 = 2.0 * (g_0 + 8.0 * pi * h_1) .* eps2 * log_eps ...
             + (8.0 * pi * h_2 - g_0) .* eps2 ...
             - 2.0 * g_1 .* eps3 * log_eps;

    % Branch 2: lambda = 1/2 (exact special case)
    branch_2 = 2.0 * g_0 .* eps2 * log_eps ...
             - g_0 .* eps2 ...
             + (1.0 / 3.0 - 2.0 * g_1) .* eps3 * log_eps;

    % Select branch
    mask_center = abs(lambda - 0.5) < th;

    result = zeros(size(lambda));
    if any(mask_center(:))
        result(mask_center) = branch_2(mask_center);
    end
    if any(~mask_center(:))
        result(~mask_center) = branch_1(~mask_center);
    end

    result = result / pi;
end


function y = Li_2(z)
    % Dilogarithm Li_2(z) via polylog(2,z).
    % Requires Symbolic Math Toolbox.
    y = polylog(2, z);
end
