function sim = rossler3_sim_new(N, dt, win_len, eps_win, A, omega, abc, noiseOpt, seed, gateOpt, couplingOpt)
%ROSSLER3_SIM
% 3-node Rossler network simulation with modular high-order mechanisms.
%
% Compatible with old interface, but internally supports:
%   couplingOpt.baseType = 'common_injection' | 'common_diffusive'
%   couplingOpt.highType = 'none' | 'phase_window13' | 'recruitment13'
%
% Old-style compatibility:
%   couplingOpt.type = 'common_injection' | 'common_diffusive' | 'common_diffusive_gate13'

    if nargin < 9 || isempty(seed)
        % do nothing
    else
        rng(seed);
    end

    % ---------------- basic checks ----------------
    assert(N > 2 && win_len >= 1, 'N must be >2 and win_len >=1');
    assert(all(size(A) == [3 3]), 'A must be 3x3');
    assert(numel(omega) == 3, 'omega must be 1x3 or 3x1');
    omega = omega(:)';

    a = abc(1); b = abc(2); c = abc(3);

    % ---------------- build eps_t ----------------
    nWin = ceil(N / win_len);
    if isscalar(eps_win)
        eps_w = repmat(eps_win, nWin, 1);
    else
        eps_w = eps_win(:);
        if numel(eps_w) == nWin
            % ok
        elseif numel(eps_w) == 1
            eps_w = repmat(eps_w, nWin, 1);
        else
            error('eps_win must be scalar or length nWin=ceil(N/win_len).');
        end
    end

    eps_t = zeros(N,1);
    for w = 1:nWin
        i1 = (w-1)*win_len + 1;
        i2 = min(w*win_len, N);
        eps_t(i1:i2) = eps_w(w);
    end

    % ---------------- compatibility layer ----------------
    if nargin < 11 || isempty(couplingOpt)
        couplingOpt = struct();
    end
    if nargin < 10 || isempty(gateOpt)
        gateOpt = struct();
    end

    % New preferred fields:
    %   couplingOpt.baseType
    %   couplingOpt.highType
    %
    % Backward compatibility:
    %   couplingOpt.type

    if ~isfield(couplingOpt, 'baseType') || isempty(couplingOpt.baseType)
        if isfield(couplingOpt, 'type')
            switch lower(couplingOpt.type)
                case 'common_injection'
                    couplingOpt.baseType = 'common_injection';
                    couplingOpt.highType = 'none';

                case 'common_diffusive'
                    couplingOpt.baseType = 'common_diffusive';
                    couplingOpt.highType = 'none';

                case 'common_diffusive_gate13'
                    couplingOpt.baseType = 'common_diffusive';
                    couplingOpt.highType = 'phase_window13';

                    % old gateOpt reused as sender gate; receiver gate defaults same
                    if ~isfield(couplingOpt,'senderGate') || isempty(couplingOpt.senderGate)
                        couplingOpt.senderGate = gateOpt;
                    end
                    if ~isfield(couplingOpt,'receiverGate') || isempty(couplingOpt.receiverGate)
                        couplingOpt.receiverGate = gateOpt;
                    end

                otherwise
                    error('Unknown couplingOpt.type');
            end
        else
            couplingOpt.baseType = 'common_diffusive';
            couplingOpt.highType = 'none';
        end
    end

    if ~isfield(couplingOpt, 'highType') || isempty(couplingOpt.highType)
        couplingOpt.highType = 'none';
    end

    % Default gates/params for new modes
    if ~isfield(couplingOpt,'senderGate') || isempty(couplingOpt.senderGate)
        couplingOpt.senderGate = default_gateopt();
    end
    if ~isfield(couplingOpt,'receiverGate') || isempty(couplingOpt.receiverGate)
        couplingOpt.receiverGate = default_gateopt();
    end
    if ~isfield(couplingOpt,'phaseGate') || isempty(couplingOpt.phaseGate)
        couplingOpt.phaseGate = default_gateopt();
    end

    % recruitment defaults
    if ~isfield(couplingOpt,'ampMode') || isempty(couplingOpt.ampMode)
        couplingOpt.ampMode = 'mean';
    end
    if ~isfield(couplingOpt,'ampScale') || isempty(couplingOpt.ampScale)
        couplingOpt.ampScale = 1.0;
    end
    if ~isfield(couplingOpt,'kr') || isempty(couplingOpt.kr)
        couplingOpt.kr = 1.0;
    end
    if ~isfield(couplingOpt,'ka') || isempty(couplingOpt.ka)
        couplingOpt.ka = 1.0;
    end
    if ~isfield(couplingOpt,'theta') || isempty(couplingOpt.theta)
        couplingOpt.theta = 0.8;
    end
    if ~isfield(couplingOpt,'beta') || isempty(couplingOpt.beta)
        couplingOpt.beta = 8;
    end
    if ~isfield(couplingOpt,'eta_a') || isempty(couplingOpt.eta_a)
        couplingOpt.eta_a = 0.05;
    end
    if ~isfield(couplingOpt,'eta_c') || isempty(couplingOpt.eta_c)
        couplingOpt.eta_c = 0.0;
    end

    % ---------------- allocate ----------------
    x = zeros(N,3); y = zeros(N,3); z = zeros(N,3);

    x(1,:) = randn(1,3);
    y(1,:) = randn(1,3);
    z(1,:) = randn(1,3);

    % record auxiliary high-order variables
    aux = struct();
    aux.mod13    = ones(N,1);
    aux.recruit3 = zeros(N,1);
    aux.a3_eff   = a * ones(N,1);
    aux.dphi12   = zeros(N,1);
    aux.dphi13   = zeros(N,1);
    aux.M12      = ones(N,1);
    aux.W13      = ones(N,1);

    % ---------------- simulate ----------------
    for i = 2:N
        % previous states
        x1 = x(i-1,1);  x2 = x(i-1,2);  x3 = x(i-1,3);
        y1 = y(i-1,1);  y2 = y(i-1,2);  y3 = y(i-1,3);
        z1 = z(i-1,1);  z2 = z(i-1,2);  z3 = z(i-1,3);

        eps_eff = eps_t(i-1);

        % ---------- 1) base coupling ----------
        [c12_base, c13_base] = compute_base_coupling(couplingOpt.baseType, eps_eff, x1, x2, x3);

        % ---------- 2) defaults for modulation ----------
        mod13    = 1;
        recruit3 = 0;
        a3_eff   = a;
        M12      = 1;
        W13      = 1;

        % phase variables
        phi1 = atan2(y1, x1);
        phi2 = atan2(y2, x2);
        phi3 = atan2(y3, x3);

        dphi12 = angle(exp(1j*(phi1 - phi2)));
        dphi13 = angle(exp(1j*(phi1 - phi3)));

        % ---------- 3) high-order mechanism ----------
        switch lower(couplingOpt.highType)

            case 'none'
                % do nothing

            case 'phase_window13'
                % sender-side coordination: 1-2
                M12 = phase_gate_from_diff(dphi12, couplingOpt.senderGate);

                % receiver window: 1-3
                W13 = phase_gate_from_diff(dphi13, couplingOpt.receiverGate);

                % effective modulation on edge 1->3
                mod13 = M12 * W13;

            case 'recruitment13'
                % phase coordination between 1 and 2
                R12 = phase_gate_from_diff(dphi12, couplingOpt.phaseGate);

                % amplitude co-activity
                A1 = abs(x1);
                A2 = abs(x2);

                switch lower(couplingOpt.ampMode)
                    case 'mean'
                        A12 = 0.5 * (A1 + A2);
                    case 'product'
                        A12 = A1 * A2;
                    otherwise
                        error('Unknown couplingOpt.ampMode');
                end

                A12n = A12 / (A12 + couplingOpt.ampScale);

                s = couplingOpt.kr * R12 + couplingOpt.ka * A12n - couplingOpt.theta;
                recruit3 = 1 ./ (1 + exp(-couplingOpt.beta * s));

                % node-3 excitability modulation
                a3_eff = a + couplingOpt.eta_a * recruit3;

                % optional edge gain on 1->3
                mod13 = 1 + couplingOpt.eta_c * recruit3;

            otherwise
                error('Unknown couplingOpt.highType');
        end

        % ---------- 4) effective couplings ----------
        c12 = c12_base;
        c13 = c13_base * mod13;

        % ---------- 5) Rossler updates ----------
        x(i,1) = x1 + dt * ( -omega(1)*y1 - z1 );
        x(i,2) = x2 + dt * ( -omega(2)*y2 - z2 + c12 );
        x(i,3) = x3 + dt * ( -omega(3)*y3 - z3 + c13 );

        y(i,1) = y1 + dt * ( omega(1)*x1 + a*y1 );
        y(i,2) = y2 + dt * ( omega(2)*x2 + a*y2 );
        y(i,3) = y3 + dt * ( omega(3)*x3 + a3_eff*y3 );

        z(i,1) = z1 + dt * ( b + z1*(x1 - c) );
        z(i,2) = z2 + dt * ( b + z2*(x2 - c) );
        z(i,3) = z3 + dt * ( b + z3*(x3 - c) );

        % ---------- record ----------
        aux.mod13(i)    = mod13;
        aux.recruit3(i) = recruit3;
        aux.a3_eff(i)   = a3_eff;
        aux.dphi12(i)   = dphi12;
        aux.dphi13(i)   = dphi13;
        aux.M12(i)      = M12;
        aux.W13(i)      = W13;
    end

    % ---------------- observations: noise/mixing ----------------
    obs = struct();
    obs.x = x; obs.y = y; obs.z = z;

    if nargin < 8 || isempty(noiseOpt) || ~isfield(noiseOpt,'type')
        noiseOpt.type = 'none';
    end

    switch lower(noiseOpt.type)
        case 'none'
            % keep obs as is

        case {'indep','common','mixing'}
            if isfield(noiseOpt,'snr_db') && ~isempty(noiseOpt.snr_db)
                sig_ref = std(x(:));
                sigma = sig_ref / (10^(noiseOpt.snr_db/20));
            elseif isfield(noiseOpt,'sigma') && ~isempty(noiseOpt.sigma)
                sigma = noiseOpt.sigma;
            else
                sigma = 0.0;
            end

            rho = 0.0;
            if strcmpi(noiseOpt.type,'common')
                if isfield(noiseOpt,'rho') && ~isempty(noiseOpt.rho)
                    rho = noiseOpt.rho;
                else
                    rho = 0.3;
                end
                rho = min(max(rho,0),1);
            end

            if rho > 0
                eta_cx = randn(N,1);
                eta_cy = randn(N,1);
                eta_cz = randn(N,1);
            else
                eta_cx = zeros(N,1);
                eta_cy = zeros(N,1);
                eta_cz = zeros(N,1);
            end

            eta_ix = randn(N,3);
            eta_iy = randn(N,3);
            eta_iz = randn(N,3);

            obs.x = x + sigma * ( rho*eta_cx + sqrt(max(1-rho^2,0))*eta_ix );
            obs.y = y + sigma * ( rho*eta_cy + sqrt(max(1-rho^2,0))*eta_iy );
            obs.z = z + sigma * ( rho*eta_cz + sqrt(max(1-rho^2,0))*eta_iz );

            if strcmpi(noiseOpt.type,'mixing')
                if isfield(noiseOpt,'alpha') && ~isempty(noiseOpt.alpha)
                    alpha = noiseOpt.alpha;
                else
                    alpha = 0.1;
                end
                if isfield(noiseOpt,'M') && ~isempty(noiseOpt.M)
                    M = noiseOpt.M;
                else
                    M = ones(3) - eye(3);
                end
                W = eye(3) + alpha * M;

                obs.x = obs.x * W';
                obs.y = obs.y * W';
                obs.z = obs.z * W';
            end

        otherwise
            error('Unknown noiseOpt.type: %s', noiseOpt.type);
    end

    % ---------------- pack output ----------------
    sim = struct();
    sim.t = (0:N-1)' * dt;
    sim.state = struct('x', x, 'y', y, 'z', z);
    sim.obs   = obs;
    sim.eps_t = eps_t;
    sim.aux   = aux;

    sim.meta = struct();
    sim.meta.N = N;
    sim.meta.dt = dt;
    sim.meta.win_len = win_len;
    sim.meta.eps_win = eps_w;
    sim.meta.A = A;
    sim.meta.omega = omega;
    sim.meta.abc = abc;
    sim.meta.noiseOpt = noiseOpt;
    sim.meta.couplingOpt = couplingOpt;
end


% ==========================================================
function [c12_base, c13_base] = compute_base_coupling(baseType, eps_eff, x1, x2, x3)

    switch lower(baseType)
        case 'common_injection'
            c12_base = eps_eff * x1;
            c13_base = eps_eff * x1;

        case 'common_diffusive'
            c12_base = eps_eff * (x1 - x2);
            c13_base = eps_eff * (x1 - x3);

        otherwise
            error('Unknown couplingOpt.baseType');
    end
end


% ==========================================================
function g = phase_gate_from_diff(dphi, gateOpt)

    if ~isfield(gateOpt,'fun') || isempty(gateOpt.fun)
        gateOpt.fun = 'softcos';
    end

    switch lower(gateOpt.fun)
        case 'softcos'
            g = 0.5 * (1 + cos(dphi));
            if isfield(gateOpt,'kappa') && ~isempty(gateOpt.kappa)
                g = g.^gateOpt.kappa;
            end

        case 'hard'
            if ~isfield(gateOpt,'theta') || isempty(gateOpt.theta)
                error('gateOpt.theta is required for hard gate');
            end
            g = double(abs(dphi) < gateOpt.theta);

        case 'gaussian'
            if ~isfield(gateOpt,'sigma') || isempty(gateOpt.sigma)
                error('gateOpt.sigma is required for gaussian gate');
            end
            g = exp(-(dphi.^2) / (2 * gateOpt.sigma^2));

        otherwise
            error('Unknown gateOpt.fun');
    end
end


% ==========================================================
function gateOpt = default_gateopt()
    gateOpt = struct();
    gateOpt.fun = 'softcos';
    gateOpt.kappa = 1;
end