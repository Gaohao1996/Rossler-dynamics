%add the path for information calculation
this_dir = fileparts(mfilename('fullpath'));   % 当前脚本所在文件夹
project_root = fileparts(this_dir);            % 上一级：project_code
addpath(genpath(fullfile(project_root,'HOIs_tools')));
addpath(genpath(fullfile(project_root,'Phase_TE_GC')));
addpath(genpath(fullfile(project_root,'OIR_HOI')));
addpath(genpath(fullfile(project_root,'MI_inferrence')));

close all;
clear;
clc;
%% Parameter setting for Rossler network system
% searching parameter
% eps_range = 0:0.05:0.3;
% eps_range = 0:0.1:0.3;
eps_range = 0.15;

M = length(eps_range);
nRep = 20;                 % repeat times for each trial

%% Rossler parameter
% matrix intialization
win_len = 1000;     %window length              % 每1000点一个耦合段
% eps_win = [zeros(5,1); 0.05*ones(10,1); zeros(5,1)]; % coupling strength(changable over windows or constant) 非平稳：0→0.05→0
A = [0 0 0;  % Network structure (information structure test) 3节点Rossler网络，测试高阶作用的信息论方法估计(决定信息结构)
     1 0 0;
     1 0 0];                     % 1->2, 1->3（先随便设，后面你再改门控/拓扑）
% omega = [1 1.04 0.97]; %Intrinsic frequency
omega = [1 1.10 0.97];
abc = [0.2 0.2 5.7]; %Rossler dynamics parameters

%% system simulation
%Time scale setting
N = 20000; dt = 0.01; % samples and time step
fs = 1/dt; %Hz
state_x = zeros(N,3,M); %state of variable x in three nodes
obs_x = zeros(N,3,M);   %obeservation of variable x in three nodes\
fs_list = [100, 50, 20, 10, 5]; 
fs_N= length(fs_list);
%Bootstrap samples for CI estimation
B = 2000;  % bootstrap resamples

%% matrix intialization
R21_mean= zeros(M,1);
R31_mean= zeros(M,1);
R21_ci= zeros(M,2);
R31_ci= zeros(M,2);



%% MI
%time scale 
GCMI_x21= zeros(M,fs_N);
GCMI_x21_ci = zeros(M,2,fs_N);
GCMI_x31= zeros(M,fs_N);
GCMI_x31_ci= zeros(M,2,fs_N);

%phase
GCMI_phi21= zeros(M,1);
GCMI_phi21_ci = zeros(M,2);
GCMI_phi31= zeros(M,1);
GCMI_phi31_ci= zeros(M,2);

GCMI_phi21_unwrap= zeros(M,1);
GCMI_phi21_unwrap_ci = zeros(M,2);
GCMI_phi31_unwrap= zeros(M,1);
GCMI_phi31_unwrap_ci= zeros(M,2);

GCMI_phix21= zeros(M,1);
GCMI_phix21_ci = zeros(M,2);
GCMI_phix31= zeros(M,1);
GCMI_phix31_ci= zeros(M,2);

GCMI_phix21_unwrap= zeros(M,1);
GCMI_phix21_unwrap_ci = zeros(M,2);
GCMI_phix31_unwrap= zeros(M,1);
GCMI_phix31_unwrap_ci= zeros(M,2);


%amplitude(power)
GCMI_ampx21= zeros(M,1);
GCMI_ampx21_ci = zeros(M,2);
GCMI_ampx31= zeros(M,1);
GCMI_ampx31_ci= zeros(M,2);



%% O-information
OI_x = zeros(M,1);
OI_x_ci = zeros(M,2);

%% S-information
SI_x = zeros(M,1);
SI_x_ci = zeros(M,2);

% referrence group
% delta_omega = zeros(nRep,M);

% O-information rate
%% ===== O-information rate (OIR) storage =====
% OIR 频域每个分量: [nfft x nRep x M]  (频率点 × 重复试验 × 耦合强度)
nfft = 128;
pmax = 10;
OIR_dO1_2f  = nan(nfft, nRep, M);
OIR_dO1o2f  = nan(nfft, nRep, M);
OIR_dO2_1f  = nan(nfft, nRep, M);
OIR_dO12f   = nan(nfft, nRep, M);

% 频率轴（只需要存一次）
f_OIR = [];


%% Transfer Entropy decompsition
source_index = 1;
target_index = 3;
model_order = 3;
delay = 1;
delayZ = 1;
phase_mode = 1;  %phase transfer entropy (GCMI)
nsurr = 100;

g_red_x = zeros(M,2);
g_red_x_ci = zeros(M,2,2);
g_syn_x = zeros(M,2);
g_syn_x_ci = zeros(M,2,2);


%%  Time period selected
burn_sec = 20;                 % 固定丢弃40秒
ana_sec  = 180;                % 固定分析100秒
burn = round(burn_sec/dt);
Lana = round(ana_sec/dt);
time_period = (burn_sec+dt):dt:(burn_sec+ana_sec);
idx = (burn+1) : (burn+Lana);  %注意要保证 burn+Lana <= N

for i = 1:M
    eps_win = eps_range(i);
    tmpR21 = zeros(nRep,1);
    tmpR31 = zeros(nRep,1);

    tmp_phiMI_21 = zeros(nRep,1); 
    tmp_phiMI_31 = zeros(nRep,1);

    tmp_phiMI_21_unwrap = zeros(nRep,1); 
    tmp_phiMI_31_unwrap = zeros(nRep,1);

    tmp_phixMI_21 = zeros(nRep,1); 
    tmp_phixMI_31 = zeros(nRep,1);

    tmp_phixMI_21_unwrap = zeros(nRep,1); 
    tmp_phixMI_31_unwrap = zeros(nRep,1);


    tmp_ampMI_21 = zeros(nRep,1); 
    tmp_ampMI_31 = zeros(nRep,1);
    
    tmp_MI_21 = zeros(nRep,fs_N); 
    tmp_MI_31 = zeros(nRep,fs_N); 

    tmp_OI = zeros(nRep,1); 
    tmp_SI = zeros(nRep,1); 

    tmp_g_red = zeros(nRep,2); 
    tmp_g_syn = zeros(nRep,2); 

    tmp_gc_red_surr = zeros(nRep, nsurr);
    tmp_gc_syn_surr = zeros(nRep, nsurr);

    phi_all_rep = cell(nRep,1);
    
    %% single experiment for storing state/obs
    % noiseOpt = struct('type','indep','snr_db',5,'rho',0.3);
    noiseOpt = struct('type','none');

    %% options for couplings in the model
    % couplingOpt =
    % {'common_injection','common_diffusive','common_diffusive_gate13'} (x1, x2-x1, x1-x2→3)

    % gateOpt = 
    % {'softcos'，'hard'}
    % gateOpt     = struct('fun','softcos','kappa',2);
    % gateOpt     = struct('fun','hard','theta',pi/6);


    % synergistic gate control

    %% Pairwise interactions
    % couplingOpt = struct('type','common_diffusive');
    % gateOpt     = struct('fun','none');


    %% Higher-order interactions
    % c13 = eps_eff * g12 * ( w1*(x1-x3) + w2*(x2-x3) );
    couplingOpt = struct('type','common_diffusive_gate13'); 
    gateOpt     = struct('fun','softcos','kappa',1);


    sim = rossler3_sim(N, dt, win_len, eps_win, A, omega, abc, noiseOpt, [], gateOpt,couplingOpt);
    state_x(:,:,i) = sim.state.x;
    obs_x(:,:,i)   = sim.obs.x;

    %% Repeat experiments for PLV
    for r = 1:nRep
        seed = r;
%         noiseOpt = struct('type','indep','snr_db',5);
        sim = rossler3_sim(N,dt,win_len,eps_win,A,omega,abc,noiseOpt, seed,gateOpt,couplingOpt);

        %% Phase locking value for each rep
        %1) phase value (x-y plane)
        %circular data
        phi1 = atan2(sim.state.y(:,1), sim.state.x(:,1));
        phi2 = atan2(sim.state.y(:,2), sim.state.x(:,2));
        phi3 = atan2(sim.state.y(:,3), sim.state.x(:,3));
        phi_all = [phi1,phi2,phi3];

        phi_all_rep{r} = phi_all;

        % linearized data
        phi1_unwrap = unwrap(phi1);
        phi2_unwrap = unwrap(phi2);
        phi3_unwrap = unwrap(phi3);

        %2) phase value (x variable)
        hx1 = hilbert(sim.state.x(:,1));
        hx2 = hilbert(sim.state.x(:,2));
        hx3 = hilbert(sim.state.x(:,3));

        phi_x1 = angle(hx1);
        phi_x2 = angle(hx2);
        phi_x3 = angle(hx3);

        phi_x1_unwrap = unwrap(phi_x1);
        phi_x2_unwrap = unwrap(phi_x2);
        phi_x3_unwrap = unwrap(phi_x3);


        %amplitude value
        amp1 = sqrt(sim.state.x(:,1).^2 + sim.state.y(:,1).^2);   % 幅度/包络
        amp2 = sqrt(sim.state.x(:,2).^2 + sim.state.y(:,2).^2);
        amp3 = sqrt(sim.state.x(:,3).^2 + sim.state.y(:,3).^2);


        dphi21 = angle(exp(1j*(phi2(idx)-phi1(idx))));
        dphi31 = angle(exp(1j*(phi3(idx)-phi1(idx))));

        tmpR21(r) = abs(mean(exp(1j*dphi21))); % PLV
        tmpR31(r) = abs(mean(exp(1j*dphi31))); % PLV

        %% MI (Phase)
        phase1 = mkVar('phi1', phi1, 'phase');
        phase2 = mkVar('phi2', phi2, 'phase');
        phase3 = mkVar('phi3', phi3, 'phase');

        phasex1 = mkVar('phi1', phi_x1, 'phase');
        phasex2 = mkVar('phi2', phi_x2, 'phase');
        phasex3 = mkVar('phi3', phi_x3, 'phase');

        % circular phase MI
        tmp_phiMI_21(r) =  gcmi_cc(phase1,phase2);
        tmp_phiMI_31(r) =  gcmi_cc(phase1,phase3);

        tmp_phixMI_21(r) = gcmi_cc(phasex1,phasex2);
        tmp_phixMI_31(r) = gcmi_cc(phasex1,phasex3);

        % unwrapped phase MI
        tmp_phiMI_21_unwrap(r) = gcmi_cc(phi1_unwrap,phi2_unwrap);
        tmp_phiMI_31_unwrap(r) = gcmi_cc(phi1_unwrap,phi3_unwrap);

        tmp_phixMI_21_unwrap(r) = gcmi_cc(phi_x1_unwrap,phi_x2_unwrap);
        tmp_phixMI_31_unwrap(r) = gcmi_cc(phi_x1_unwrap,phi_x3_unwrap);



        %% MI (amplitude)
        tmp_ampMI_21(r) = gcmi_cc(amp1,amp2);
        tmp_ampMI_31(r) = gcmi_cc(amp1,amp3);

        %% MI calculation with different amount of effective samples (different time scale)
        for k = 1:fs_N
            [x_ds, fs_eff] = downsample_timeseries(sim.state.x(idx,:), fs, fs_list(k)); 
            % opts = struct('k',6,'zscore',true,'eps',1e-15,'metric','chebychev');
            
            %MI between 1 and 2 , 1 and 3 after resampling

            tmp_MI_21(r,k) = gcmi_cc(x_ds(:,1), x_ds(:,2)); %GCMI
            tmp_MI_31(r,k) = gcmi_cc(x_ds(:,1), x_ds(:,3)); %GCMI

            %KNN MI
            % tmp_MI_21(r,k) = mi_ksg(x_ds(:,1), x_ds(:,2),opts);
            % tmp_MI_31(r,k) = mi_ksg(x_ds(:,1), x_ds(:,3),opts);
        end


        %% O-information and S-information 
        Xgc = copnorm(sim.state.x(idx,:));
        Xgc = bsxfun(@minus, Xgc, mean(Xgc,1));  
        % demeaned: true if input has already been zero-mean (e.g., copnorm
        % output), recommended when sample is not enough
        H1 = @(Y,lb) entropy_gc(Y,true,true,lb); %(input variable, bias correction, demean, logbase)
        Omega1 = o_information(Xgc, H1, 2);
        tmp_OI(r) = Omega1;  
        tmp_SI(r) = s_information(Xgc,H1,2);

%        % referrence group (whether bias correction and demean methods have influence)
%        % H2 = @(Y,lb) entropy_gc(Y,false,true,lb);
%        % Omega2 = o_information(Xgc, H2, 2);
%        % delta_omega(r,i) = Omega1-Omega2;

      
       %% O-information rate (per repetition)
       % 使用 idx 选定的分析时间段；输入必须是 [samples x channels]
       x_oir = sim.state.x(idx, :);     % [Nsamp x 3]
       x_oir = detrend(x_oir, 'constant');   % 去均值（很重要）
       x_oir = zscore(x_oir);               % 可选：缩放到同量级（推荐）

       x_oir = x_oir + 1e-6*randn(size(x_oir));  % 超小噪声，打破秩亏
       fs_oir  = fs;                      % 建议 fs = 1/dt (例如 100Hz)

       % OIR 专用 opts（避免和你上面 opts 混淆，也更不容易出错）
       opts_oir = struct();
       opts_oir.var_order  = 1:3;
       opts_oir.Mv         = [1 1 1];
       opts_oir.iM         = [1 2 3];       
       opts_oir.j          = 3;           % 目标变量（加入）
       opts_oir.nfft       = nfft;   % 512
       opts_oir.pmax       = pmax;   % 10
       % opts.bands = [0,5];
       opts_oir.cond_names = {'rossler'};

       results_oir = oir_flexible({x_oir}, fs_oir, opts_oir);

       % % 可选：诊断（你如果不想每次都检查，可以注释）
       % diag_oir = oir_consistency_diagnostics(results_oir);
       % if diag_oir(1).('dO1_2').relerr > 0.05 || diag_oir(1).('dO1o2').relerr > 0.05 || diag_oir(1).('dO2_1').relerr > 0.10
       %     disp('significant error between OIR time/frequency domain')
       % end

       Roir = results_oir.cond(1);

       % 频率轴（只存一次）
       if isempty(f_OIR)
           f_OIR = Roir.f;
       end

       % 存每个 rep 的频域曲线（半透明图需要这个）
       OIR_dO1_2f(:, r, i) = Roir.dO1_2f;
       OIR_dO1o2f(:, r, i) = Roir.dO1o2f;
       OIR_dO2_1f(:, r, i) = Roir.dO2_1f;
       OIR_dO12f(:, r, i)  = Roir.dO12f;

       %% Transfer Entropy decomposition(per repetition)
       [path_red, path_syn, g_red, g_syn] = TE_syn_red(phi_all, source_index, target_index, model_order, delay,delayZ, phase_mode);
       tmp_g_red(r,:) = g_red;
       tmp_g_syn(r,:) = g_syn;

       [gc_red_surr, gc_syn_surr] = ...
           CTE_surr(phi_all, model_order, delay, path_red, path_syn, ...
           nsurr, source_index, target_index,delayZ, phase_mode);

       tmp_gc_red_surr(r,:) = gc_red_surr(:).';
       tmp_gc_syn_surr(r,:) = gc_syn_surr(:).';

    end

    
    score_syn = tmp_g_syn(:,2);
    feat_all = [tmp_g_red(:,2), tmp_g_syn(:,2)];
    feat_med = median(feat_all,1);
    dist_all = sum((feat_all - feat_med).^2, 2);

    [~, idx_maxsyn] = max(score_syn);

    cand = find(score_syn >= median(score_syn));
    [~, ii] = min(dist_all(cand));
    idx_typical = cand(ii);

    cand0 = find(abs(score_syn) <= median(abs(score_syn)));
    [~, ii] = min(dist_all(cand0));
    idx_ctrl = cand0(ii);

    phi_typical = phi_all_rep{idx_typical};
    phi_maxsyn  = phi_all_rep{idx_maxsyn};
    phi_ctrl    = phi_all_rep{idx_ctrl};



    %% PLV Bootstrap (percentile)
    R21_mean(i) = mean(tmpR21);
    R31_mean(i) = mean(tmpR31);

    bootPLV_21 = bootstrp(B, @mean, tmpR21);
    bootPLV_31 = bootstrp(B, @mean, tmpR31);

    R21_ci(i,:) = prctile(bootPLV_21, [2.5 97.5]);
    R31_ci(i,:) = prctile(bootPLV_31, [2.5 97.5]);

    % PLV 必须在 [0,1]（一般 percentile 不会出界，但保险起见）
    R21_ci(i,:) = max(min(R21_ci(i,:), 1), 0);
    R31_ci(i,:) = max(min(R31_ci(i,:), 1), 0);

    
    %% MI(phase) bootstrap
    %% 1) x-y 相平面相位
    GCMI_phi21(i) = mean(tmp_phiMI_21);
    GCMI_phi31(i) = mean(tmp_phiMI_31);

    boot_phi21 = bootstrp(B, @mean, tmp_phiMI_21);
    boot_phi31 = bootstrp(B, @mean, tmp_phiMI_31);

    GCMI_phi21_ci(i,:) = sort(prctile(boot_phi21, [2.5 97.5]), 2);
    GCMI_phi31_ci(i,:) = sort(prctile(boot_phi31, [2.5 97.5]), 2);


    %% 2) x-y 相平面相位（unwrap）
    GCMI_phi21_unwrap(i) = mean(tmp_phiMI_21_unwrap);
    GCMI_phi31_unwrap(i) = mean(tmp_phiMI_31_unwrap);

    boot_phi21_unwrap = bootstrp(B, @mean, tmp_phiMI_21_unwrap);
    boot_phi31_unwrap = bootstrp(B, @mean, tmp_phiMI_31_unwrap);

    GCMI_phi21_unwrap_ci(i,:) = sort(prctile(boot_phi21_unwrap, [2.5 97.5]), 2);
    GCMI_phi31_unwrap_ci(i,:) = sort(prctile(boot_phi31_unwrap, [2.5 97.5]), 2);


    %% 3) x 维度相位
    GCMI_phix21(i) = mean(tmp_phixMI_21);
    GCMI_phix31(i) = mean(tmp_phixMI_31);

    boot_phix21 = bootstrp(B, @mean, tmp_phixMI_21);
    boot_phix31 = bootstrp(B, @mean, tmp_phixMI_31);

    GCMI_phix21_ci(i,:) = sort(prctile(boot_phix21, [2.5 97.5]), 2);
    GCMI_phix31_ci(i,:) = sort(prctile(boot_phix31, [2.5 97.5]), 2);


    %% 4) x 维度相位（unwrap）
    GCMI_phix21_unwrap(i) = mean(tmp_phixMI_21_unwrap);
    GCMI_phix31_unwrap(i) = mean(tmp_phixMI_31_unwrap);

    boot_phix21_unwrap = bootstrp(B, @mean, tmp_phixMI_21_unwrap);
    boot_phix31_unwrap = bootstrp(B, @mean, tmp_phixMI_31_unwrap);

    GCMI_phix21_unwrap_ci(i,:) = sort(prctile(boot_phix21_unwrap, [2.5 97.5]), 2);
    GCMI_phix31_unwrap_ci(i,:) = sort(prctile(boot_phix31_unwrap, [2.5 97.5]), 2);

    %% MI(amplitude) bootstrap
    GCMI_ampx21(i) = mean(tmp_ampMI_21);
    GCMI_ampx31(i) = mean(tmp_ampMI_31);
    bootampMI_21 = bootstrp(B, @mean, tmp_ampMI_21);
    bootampMI_31 = bootstrp(B, @mean, tmp_ampMI_31);
    GCMI_ampx21_ci(i,:) = prctile(bootampMI_21, [2.5 97.5]);
    GCMI_ampx31_ci(i,:) = prctile(bootampMI_31, [2.5 97.5]);
    GCMI_ampx21_ci(i,:) = sort(GCMI_ampx21_ci(i,:),2);
    GCMI_ampx31_ci(i,:) = sort(GCMI_ampx31_ci(i,:),2);


    %% MI bootstrap
    for v = 1:fs_N
        GCMI_x21(i,v) = mean(tmp_MI_21(:,v));
        GCMI_x31(i,v) = mean(tmp_MI_31(:,v));
        bootMI_21 = bootstrp(B, @mean, tmp_MI_21(:,v));
        bootMI_31 = bootstrp(B, @mean, tmp_MI_31(:,v));
        GCMI_x21_ci(i,:,v) = prctile(bootMI_21, [2.5 97.5]);
        GCMI_x31_ci(i,:,v) = prctile(bootMI_31, [2.5 97.5]);
        GCMI_x21_ci(i,:,v) = sort(GCMI_x21_ci(i,:,v),2);
        GCMI_x31_ci(i,:,v) = sort(GCMI_x31_ci(i,:,v),2);
    end

    %% OI bootstrap（如果 tmp_OI 有填）
    OI_x(i) = mean(tmp_OI);
    bootOI  = bootstrp(B, @mean, tmp_OI);
    OI_x_ci(i,:) = prctile(bootOI, [2.5 97.5]);
    OI_x_ci(i,:) = sort(OI_x_ci(i,:), 2);

    %% SI bootstrap
    SI_x(i) = mean(tmp_SI);
    bootSI  = bootstrp(B, @mean, tmp_SI);
    SI_x_ci(i,:) = prctile(bootSI, [2.5 97.5]);
    SI_x_ci(i,:) = sort(SI_x_ci(i,:), 2);

    % %% TE decomp bootstrap
    %% TE decomp mean + bootstrap CI (3 components)
    % g_red_x(i,:) = mean(tmp_g_red, 1);   % [1x2]
    % g_syn_x(i,:) = mean(tmp_g_syn, 1);   % [1x2]
    % 
    % for v = 1:2
    %     bootRed = bootstrp(B, @mean, tmp_g_red(:,v));         % [B x 1]
    %     ciRed   = prctile(bootRed, [2.5 97.5]);               % [1 x 2]
    %     g_red_x_ci(i,v,:) = sort(ciRed, 2);                   % write into [1x1x2]
    % 
    %     bootSyn = bootstrp(B, @mean, tmp_g_syn(:,v));
    %     ciSyn   = prctile(bootSyn, [2.5 97.5]);
    %     g_syn_x_ci(i,v,:) = sort(ciSyn, 2);
    % end




    %% TE decomposition plot
    g_red_plot = mean(tmp_g_red, 1);              % [1x2]
    g_syn_plot = mean(tmp_g_syn, 1);              % [1x2]
    gc_red_plot = mean(tmp_gc_red_surr, 1).';     % [nsurr x 1]
    gc_syn_plot = mean(tmp_gc_syn_surr, 1).';     % [nsurr x 1]

    plot_TE_path_significance(path_red, g_red_plot, gc_red_plot, ...
        path_syn, g_syn_plot, gc_syn_plot, ...
        source_index, target_index);
    sgtitle(sprintf('Transfer entropy decomposition at eps = %.3f', eps_win));


end


time = sim.t;

%baseline
baseline21 = R21_mean(1);  % eps=0
baseline31 = R31_mean(1);

% baseline_phiMI21= GCMI_phix21(1);
% baseline_phiMI31= GCMI_phix31(1);

% baseline_ampMI21= GCMI_phix21(1);
% baseline_phiMI31= GCMI_phix31(1);

baseline_MI21 = GCMI_x21(1,1); %oringal sample rate with eps = 0
baseline_MI31 = GCMI_x31(1,1); %oringal sample rate with eps = 0

baseline_OI = OI_x(1);
baseline_SI = SI_x(1);

baseline_TE = g_red_x(:,1); % TE as the baseline

%% Visualization
%% phase plane

figure
subplot(3,1,1)
plot(time,phi_typical(:,1))
xlabel('time')
ylabel('phase')
title('phase of node 1')
subplot(3,1,2)
plot(time,phi_typical(:,2))
xlabel('time')
ylabel('phase')
title('phase of node 2')
subplot(3,1,3)
plot(time,phi_typical(:,3))
xlabel('time')
ylabel('phase')
title('phase of node 3')

% phase sum
% phi_12 = phi_typical(:,1) + phi_typical(:,2);

% phase difference
% phi_12 = phi_typical(:,1) - phi_typical(:,2);

% phase product
phi_12 = phi_typical(:,1).*phi_typical(:,2);

complex_phi = [cos(phi_12),sin(phi_12)];
plot_tf_feature_joint_structure(complex_phi, phi_typical(:,3), ...
    'mode', 'joint', ...
    'nbins', 6, ...
    'group_method', 'quantile', ...
    'x_method', 'direct', ...
    'x_dims', [1 2], ...
    'copula_norm_X', true, ...
    'copula_norm_Z', true, ...
    'plot_type_2d', 'overlay_scatter', ...
    'title_str', 'Joint structure conditioned on phase bins');

% %--'overlay_scatter' | 'subplot_scatter' | 'contour'


%% influence of coupling strength (eps and sample amount)

%% Obeserved state with all eps 
figure
for k = 2:M
   subplot(M-1,1,k-1) 
   plot(time_period,obs_x(idx,:,k))
   xlabel('time(0.01s)')
   ylabel('x')
   legend('Node1 State x','Node2 State x','Node3 State x')
   title(sprintf('Observed state of x over all time at eps = %.2f', eps_range(k)))
end

% %% Trajectory at eps = 0
% figure
% plot3(sim.state.x(:,1),sim.state.y(:,1),sim.state.z(:,1))
% grid on;
% xlabel('X');ylabel('Y');zlabel('Z');
% title('Dyanmics of Node 1 in Rossler system at eps = 0(Trajectory)')


%% Phase space 
%PLV visualization for coupling phase judgement (weak to strong)
figure; 
subplot(2,1,1); hold on; box on;
yerr21 = [R21_mean - R21_ci(:,1), R21_ci(:,2) - R21_mean];
errorbar(eps_range, R21_mean, yerr21(:,1), yerr21(:,2), 'o-', 'LineWidth', 1);

yline(baseline21, '--', 'Baseline (eps=0)', 'LineWidth', 1);
yline(0.9, ':', 'PLV = 0.9', 'LineWidth', 1);

xlabel('eps'); ylabel('PLV |<e^{i\Delta\phi}>|');
title('Phase locking between Node2 and Node1: PLV vs eps');
ylim([0 1]);

subplot(2,1,2); hold on; box on;
yerr31 = [R31_mean - R31_ci(:,1), R31_ci(:,2) - R31_mean];
errorbar(eps_range, R31_mean, yerr31(:,1), yerr31(:,2), 'o-', 'LineWidth', 1);

yline(baseline31, '--', 'Baseline (eps=0)', 'LineWidth', 1);
yline(0.9, ':', 'PLV = 0.9', 'LineWidth', 1);

xlabel('eps'); ylabel('PLV |<e^{i\Delta\phi}>|');
title('Phase locking between Node3 and Node1: PLV vs eps');
ylim([0 1]);


%% Information estimation 
%% MI change with different time scale
% figure; 
% subplot(2,1,1)
% hold on;
% for k = 1:fs_N
%     y = GCMI_x21(:,k);
%     % errorbar 需要的是 “误差长度” 而不是CI端点
%     ylow  = y - squeeze(GCMI_x21_ci(:,1,k));
%     yhigh = squeeze(GCMI_x21_ci(:,2,k)) - y;
% 
%     errorbar(eps_range, y, ylow, yhigh, 'o-', 'LineWidth', 1, ...
%         'DisplayName', sprintf('fs=%g', fs_list(k)));
% end
% yline(baseline_MI21, '--', sprintf('Baseline (eps=%g, fs=%g)', eps_range(1), fs_list(1)), 'LineWidth', 1);
% xlabel('eps');
% ylabel('GCMI (from x2 to x1)');
% title('GCMI x2→x1 vs coupling strength (different downsampling)');
% % ylabel('MI(KNN) (from x2 to x1)');
% % title('MI(KNN) x2→x1 vs coupling strength (different downsampling)');
% legend('Location','best'); box on;
% 
% subplot(2,1,2)
% hold on;
% for k = 1:fs_N
%     y = GCMI_x31(:,k);
% 
%     ylow  = y - squeeze(GCMI_x31_ci(:,1,k));
%     yhigh = squeeze(GCMI_x31_ci(:,2,k)) - y;
% 
%     errorbar(eps_range, y, ylow, yhigh, 'o-', 'LineWidth', 1, ...
%         'DisplayName', sprintf('fs=%g', fs_list(k)));
% end
% yline(baseline_MI31, '--', sprintf('Baseline (eps=%g, fs=%g)', eps_range(1), fs_list(1)), 'LineWidth', 1);
% xlabel('eps');
% ylabel('GCMI  (from x3 to x1)');
% title('GCMI  x3→x1 vs coupling strength (different downsampling)');
% % ylabel('MI(KNN)  (from x3 to x1)');
% % title('MI(KNN)  x3→x1 vs coupling strength (different downsampling)');
% legend('Location','best'); box on;

%% MI with different feature
figure; 
subplot(2,1,1); hold on; box on;
yerr21_MI = [GCMI_x21(:,1) - GCMI_x21_ci(:,1,1), GCMI_x21_ci(:,2,1) - GCMI_x21(:,1)];
yerr21_phiMI = [GCMI_phi21 - GCMI_phi21_ci(:,1), GCMI_phi21_ci(:,2) - GCMI_phi21];
yerr21_ampMI = [GCMI_ampx21 - GCMI_ampx21_ci(:,1), GCMI_ampx21_ci(:,2) - GCMI_ampx21];
errorbar(eps_range, GCMI_x21(:,1), yerr21_MI(:,1), yerr21_MI(:,2), 'o-', 'LineWidth', 1);
errorbar(eps_range, GCMI_phi21, yerr21_phiMI(:,1), yerr21_phiMI(:,2), 'o-', 'LineWidth', 1);
errorbar(eps_range, GCMI_ampx21, yerr21_ampMI(:,1), yerr21_ampMI(:,2), 'o-', 'LineWidth', 1);
yline(baseline_MI21, '--', 'Baseline (eps=0)', 'LineWidth', 1);
xlabel('eps'); ylabel('MI(phase vector)');
legend('MI','MI(phase)','MI(amplitude)')
title('MI over node 1 and 2 from different features');
subplot(2,1,2); hold on; box on;
yerr31_MI = [GCMI_x31(:,1) - GCMI_x31_ci(:,1,1), GCMI_x31_ci(:,2,1) - GCMI_x31(:,1)];
yerr31_phiMI = [GCMI_phi31 - GCMI_phi31_ci(:,1), GCMI_phi31_ci(:,2) - GCMI_phi31];
yerr31_ampMI = [GCMI_ampx31 - GCMI_ampx31_ci(:,1), GCMI_ampx31_ci(:,2) - GCMI_ampx31];
errorbar(eps_range, GCMI_x31(:,1), yerr31_MI(:,1), yerr31_MI(:,2), 'o-', 'LineWidth', 1);
errorbar(eps_range, GCMI_phi31, yerr31_phiMI(:,1), yerr31_phiMI(:,2), 'o-', 'LineWidth', 1);
errorbar(eps_range, GCMI_ampx31, yerr31_ampMI(:,1), yerr31_ampMI(:,2), 'o-', 'LineWidth', 1);
yline(baseline_MI31, '--', 'Baseline (eps=0)', 'LineWidth', 1);
xlabel('eps'); ylabel('MI(phase vector)');
title('MI over node 1 and 3 from different features');



%% MI over different phase characters (phase plane, hilbert phase, unwrapped phase)
figure;

subplot(2,1,1); hold on; box on;
yerr21_phi = [GCMI_phi21 - GCMI_phi21_ci(:,1), GCMI_phi21_ci(:,2) - GCMI_phi21];
yerr21_phi_unwrap = [GCMI_phi21_unwrap - GCMI_phi21_unwrap_ci(:,1), GCMI_phi21_unwrap_ci(:,2) - GCMI_phi21_unwrap];
yerr21_phix = [GCMI_phix21 - GCMI_phix21_ci(:,1), GCMI_phix21_ci(:,2) - GCMI_phix21];
yerr21_phix_unwrap = [GCMI_phix21_unwrap - GCMI_phix21_unwrap_ci(:,1), GCMI_phix21_unwrap_ci(:,2) - GCMI_phix21_unwrap];

errorbar(eps_range, GCMI_phi21,         yerr21_phi(:,1),         yerr21_phi(:,2),         'o-', 'LineWidth', 1);
errorbar(eps_range, GCMI_phi21_unwrap,  yerr21_phi_unwrap(:,1),  yerr21_phi_unwrap(:,2),  's-', 'LineWidth', 1);
errorbar(eps_range, GCMI_phix21,        yerr21_phix(:,1),        yerr21_phix(:,2),        '^-', 'LineWidth', 1);
errorbar(eps_range, GCMI_phix21_unwrap, yerr21_phix_unwrap(:,1), yerr21_phix_unwrap(:,2), 'd-', 'LineWidth', 1);

xlabel('eps'); ylabel('MI');
title('Phase-based MI over node 1 and 2');
legend('\phi_{xy}', '\phi_{xy} unwrap', '\phi_x', '\phi_x unwrap', 'Location', 'best');


subplot(2,1,2); hold on; box on;
yerr31_phi = [GCMI_phi31 - GCMI_phi31_ci(:,1), GCMI_phi31_ci(:,2) - GCMI_phi31];
yerr31_phi_unwrap = [GCMI_phi31_unwrap - GCMI_phi31_unwrap_ci(:,1), GCMI_phi31_unwrap_ci(:,2) - GCMI_phi31_unwrap];
yerr31_phix = [GCMI_phix31 - GCMI_phix31_ci(:,1), GCMI_phix31_ci(:,2) - GCMI_phix31];
yerr31_phix_unwrap = [GCMI_phix31_unwrap - GCMI_phix31_unwrap_ci(:,1), GCMI_phix31_unwrap_ci(:,2) - GCMI_phix31_unwrap];

errorbar(eps_range, GCMI_phi31,         yerr31_phi(:,1),         yerr31_phi(:,2),         'o-', 'LineWidth', 1);
errorbar(eps_range, GCMI_phi31_unwrap,  yerr31_phi_unwrap(:,1),  yerr31_phi_unwrap(:,2),  's-', 'LineWidth', 1);
errorbar(eps_range, GCMI_phix31,        yerr31_phix(:,1),        yerr31_phix(:,2),        '^-', 'LineWidth', 1);
errorbar(eps_range, GCMI_phix31_unwrap, yerr31_phix_unwrap(:,1), yerr31_phix_unwrap(:,2), 'd-', 'LineWidth', 1);

xlabel('eps'); ylabel('MI');
title('Phase-based MI over node 1 and 3');
legend('\phi_{xy}', '\phi_{xy} unwrap', '\phi_x', '\phi_x unwrap', 'Location', 'best');





%% O-information 
figure;
yerr_OI = [OI_x - OI_x_ci(:,1), OI_x_ci(:,2) - OI_x];
errorbar(eps_range, OI_x, yerr_OI(:,1), yerr_OI(:,2), 'o-', 'LineWidth', 1);
yline(baseline_OI, '--', 'Baseline (eps=0)', 'LineWidth', 1);
xlabel('eps'); ylabel('O_information (variable x )');
title('O-information change among nodes with different coupling strength');

%% S-information 
figure;
yerr_SI = [SI_x - SI_x_ci(:,1), SI_x_ci(:,2) - SI_x];
errorbar(eps_range, SI_x, yerr_SI(:,1), yerr_SI(:,2), 'o-', 'LineWidth', 1);
yline(baseline_SI, '--', 'Baseline (eps=0)', 'LineWidth', 1);
xlabel('eps'); ylabel('S_information (variable x )');
title('S-information change among nodes with different coupling strength');


%% O-information rate (4 part)
OIR_fields = {'dO1_2f','dO1o2f','dO2_1f','dO12f'};
OIR_data   = {OIR_dO1_2f, OIR_dO1o2f, OIR_dO2_1f, OIR_dO12f};

cols = turbo(M);  % 或 parula(M)
figure; 
for k = 1:4
    subplot(2,2,k)
    hold on;
    h_leg = gobjects(M,1);   % 存 legend 句柄
    legtxt = cell(M,1);      % 存 legend 文本

    for i = 1:M
        data_i = squeeze(OIR_data{k}(:, :, i)).';   % [nRep x nfft]

        % plot IQR + median
        h_leg(i) = plot_iqr_shaded(f_OIR, data_i, cols(i,:), 0.2);

        % legend text
        legtxt{i} = sprintf('\\epsilon = %.3f', eps_range(i));
    end

    xlabel('Frequency (Hz)');
    ylabel(OIR_fields{k}, 'Interpreter','none');
    xlim([0 5]);
    title(OIR_fields{k}, 'Interpreter','none');
    legend(h_leg, legtxt, 'Location','best', 'Interpreter','tex');
    grid on;
%     legend(h_leg, legtxt, ...
%         'Location','best', ...
%         'Interpreter','tex');   % tex 支持 \epsilon
end


%% Transfer Entropy Decompsition
% x positions: decomposition steps
% x_pos = [1 2];
% figure; hold on;
% for i = 1:M
%     yvals = g_red_x(i,:);  % [TE, CTE|Z]
%     scatter(x_pos, yvals, 60, eps_range(i)*ones(1,2), 'filled', ...
%         'MarkerFaceAlpha', 0.8);
% end
% xlim([0.5 2.5]);
% xticks([1 2]);
% xlabel('Decomposition step (1=TE, 2=CTE|Z)');
% ylabel('Redundant TE (bits)');
% title(sprintf('Redundancy path: step1 TE(%d\\rightarrow%d), step2 CTE(%d\\rightarrow%d|%d)', ...
%     source_index, target_index, source_index, target_index, setdiff(1:3,[source_index target_index])));
% colormap(turbo);
% cb = colorbar; cb.Label.String = '\epsilon';
% grid on; box on;



