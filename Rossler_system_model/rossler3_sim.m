function sim = rossler3_sim(N, dt, win_len, eps_win, A, omega, abc, noiseOpt, seed, gateOpt,couplingOpt )
%ROSSLER3_SIM 3-node Rössler network simulation with windowed coupling and noise options
%
% Inputs
%   N        : total samples (time steps)
%   dt       : time step (e.g., 0.01)
%   win_len  : window length in samples (used to apply piecewise coupling)
%   eps_win  : coupling strength per window [nWin x 1] OR scalar eps
%              - if scalar, constant coupling
%              - if vector, piecewise constant coupling by windows
%   A        : adjacency / weight matrix [3 x 3]
%              - A(h,g) weight from g -> h (can be directed/weighted)
%   omega    : intrinsic frequency per node [1 x 3] (e.g., [1 1.02 0.98])
%   abc      : [a b c] parameters of Rössler (e.g., [0.2 0.2 5.7])
%   noiseOpt : struct controlling noise (see below)
%   seed     : RNG seed (optional; set [] to skip)
%
% noiseOpt fields (examples):
%   noiseOpt.type = 'none' | 'indep' | 'common' | 'mixing'
%   ---- for 'indep' or 'common' (additive observation noise on x,y,z) ----
%   noiseOpt.snr_db = 10;   % (recommended) SNR in dB, relative to signal std
%       OR
%   noiseOpt.sigma  = 0.1;  % absolute noise std (used if snr_db missing)
%   ---- for 'common' ----
%   noiseOpt.rho = 0.3;     % common noise proportion [0..1]
%   ---- for 'mixing' (instantaneous linear mixing after noise) ----
%   noiseOpt.alpha = 0.1;   % mixing strength (0=no mixing)
%   noiseOpt.M = ones(3)-eye(3); % optional mixing pattern [3x3]
%
% Output
%   sim: struct with fields
%     .t        [N x 1] time vector
%     .state    true states: .x .y .z each [N x 3]
%     .obs      observed signals (after noise/mixing): .x .y .z each [N x 3]
%     .eps_t    [N x 1] coupling strength over time
%     .meta     parameters used
%
% Notes
% - Coupling is diffusive on x: v(h) = sum_g A(h,g)*(x_g - x_h)
% - You can later implement redundancy/synergy gating by modifying eps_t
%   or by replacing the coupling term (hook marked below).

    if nargin < 10 || isempty(seed)
        % do nothing
    else
        rng(seed);
    end

    % Basic checks
    assert(N > 2 && win_len >= 1, 'N must be >2 and win_len >=1');
    assert(all(size(A) == [3 3]), 'A must be 3x3');
    assert(numel(omega) == 3, 'omega must be 1x3 or 3x1');
    omega = omega(:)'; % row

    a = abc(1); b = abc(2); c = abc(3);

    % Build time-varying coupling eps_t (piecewise constant by windows)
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

    % Degree normalization option (node-wise). Safer than global average.
    deg = sum(A, 2);                 % [3x1] in-strength (row sum)
    deg(deg == 0) = 1;               % avoid divide-by-zero
    invdeg = 1 ./ deg;

    % Allocate
    x = zeros(N,3); y = zeros(N,3); z = zeros(N,3);

    % Initial state (random)
    x(1,:) = randn(1,3);
    y(1,:) = randn(1,3);
    z(1,:) = randn(1,3);

    % Simulate (Euler)
        for i = 2:N
            % states at previous step
            x1 = x(i-1,1);  x2 = x(i-1,2);  x3 = x(i-1,3);
            y1 = y(i-1,1);  y2 = y(i-1,2);  y3 = y(i-1,3);
            z1 = z(i-1,1);  z2 = z(i-1,2);  z3 = z(i-1,3);

            eps_eff = eps_t(i-1);

            % default coupling inputs to x2 and x3 equations
            c12 = 0;   % contribution of edge 1->2
            c13 = 0;   % contribution of edge 1->3
            w1 = 1;
            w2 = 0.5;

            % ---------- compute gate g12 if needed ----------
            g12 = 1;

            if isfield(gateOpt,'fun') && ~strcmpi(gateOpt.fun,'none')
                phi1 = atan2(y1, x1);
                phi2 = atan2(y2, x2);
                dphi12 = angle(exp(1j*(phi1 - phi2)));   % wrapped phase difference in [-pi, pi]

                switch lower(gateOpt.fun)
                    case 'softcos'
                        % soft gate in [0,1]
                        g12 = 0.5 * (1 + cos(dphi12));

                        if isfield(gateOpt,'kappa') && ~isempty(gateOpt.kappa)
                            g12 = g12.^gateOpt.kappa;
                        end

                    case 'hard'
                        % hard threshold gate
                        % gateOpt.theta e.g. pi/6 or pi/4
                        theta = gateOpt.theta;
                        g12 = double(abs(dphi12) < theta);

                    otherwise
                        error('Unknown gateOpt.fun');
                end
            end

            % ---------- coupling model ----------
            switch lower(couplingOpt.type)

                case 'common_injection'
                    % pure common-source injection: x1 directly drives x2 and x3
                    c12 = eps_eff * x1;
                    c13 = eps_eff * x1;

                case 'common_diffusive'
                    % common-source diffusive coupling
                    c12 = eps_eff * (x1 - x2);
                    c13 = eps_eff * (x1 - x3);

                case 'common_diffusive_gate13'
                    % diffusive common source + single-edge gate on 1->3
                    c12 = eps_eff * (x1 - x2);
                    c13 = eps_eff * g12 * ( w1*(x1-x3) + w2*(x2-x3) );

                otherwise
                    error('Unknown couplingOpt.type');
            end

            % ---------- Rossler updates ----------
            x(i,1) = x1 + dt * ( -omega(1)*y1 - z1 );
            x(i,2) = x2 + dt * ( -omega(2)*y2 - z2 + c12 );
            x(i,3) = x3 + dt * ( -omega(3)*y3 - z3 + c13 );

            y(i,1) = y1 + dt * ( omega(1)*x1 + a*y1 );
            y(i,2) = y2 + dt * ( omega(2)*x2 + a*y2 );
            y(i,3) = y3 + dt * ( omega(3)*x3 + a*y3 );

            z(i,1) = z1 + dt * ( b + z1*(x1 - c) );
            z(i,2) = z2 + dt * ( b + z2*(x2 - c) );
            z(i,3) = z3 + dt * ( b + z3*(x3 - c) );

        end
    % Observations: add noise and/or mixing
    obs = struct();
    obs.x = x; obs.y = y; obs.z = z;

    if nargin < 9 || isempty(noiseOpt) || ~isfield(noiseOpt,'type')
        noiseOpt.type = 'none';
    end

    switch lower(noiseOpt.type)
        case 'none'
            % keep obs as is

        case {'indep','common','mixing'}
            % Add observation noise (indep/common) first, then mixing if requested
            % Determine sigma per variable using snr_db or absolute sigma
            if isfield(noiseOpt,'snr_db') && ~isempty(noiseOpt.snr_db)
                % sigma based on signal std (use x only as reference scale; can extend)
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

            % Generate noise for x,y,z
            % common component: same across nodes at each time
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

            % Instantaneous mixing (volume conduction / leakage)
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

    % Pack output
    sim = struct();
    sim.t = (0:N-1)' * dt;
    sim.state = struct('x', x, 'y', y, 'z', z);
    sim.obs   = obs;
    sim.eps_t = eps_t;

    sim.meta = struct();
    sim.meta.N = N;
    sim.meta.dt = dt;
    sim.meta.win_len = win_len;
    sim.meta.eps_win = eps_w;
    sim.meta.A = A;
    sim.meta.omega = omega;
    sim.meta.abc = abc;
    sim.meta.noiseOpt = noiseOpt;
end

