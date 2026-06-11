% TP4 - Comunicacoes sem Fios
% Parte 2 - MU MIMO-OFDM em uplink e downlink
% Aluno: Ricardo Ferreira - 103425
%
% K=2 utilizadores com partilha dos mesmos recursos tempo/frequencia.
% Separacao/precodificacao por ZF e MMSE, no dominio da frequencia.
% As figuras ficam apenas abertas no MATLAB; nenhum ficheiro e guardado.

clear; clc; close all;
rng(103425);

%% Parametros gerais
p.Nfft  = 256;
p.Nused = 192;
p.Fs    = 3.84e6;
p.Tg    = 5.21e-6;
p.Tu    = p.Nfft/p.Fs;
p.Ts    = p.Tu + p.Tg;
p.Ncp   = round(p.Tg*p.Fs);

p.guard      = (p.Nfft - p.Nused)/2;
p.active_idx = p.guard+1:p.Nfft-p.guard;

p.Nsym     = 1e4;      % maximo de simbolos OFDM por ponto
p.minSym   = 500;      % minimo antes de poder parar
p.minErr   = 1000;     % paragem antecipada em BER alta
p.berFloor = 1e-6;     % apenas para desenhar em escala logaritmica

EbN0 = -8:4:32;
M    = 4;              % QPSK
K    = 2;              % dois utilizadores
kmod = log2(M);

%% Ficheiros fornecidos
add_project_paths();
pdp_file = find_local_file('channel_pdp.mat');
if isempty(pdp_file)
    error('Nao encontrei channel_pdp.mat. Coloca o ficheiro na pasta do script, na pasta Matlab ou no MATLAB path.');
end
if isempty(which('channel_gen'))
    error('Nao encontrei channel_gen.m. Coloca o ficheiro na pasta do script, na pasta Matlab ou no MATLAB path.');
end
load(pdp_file, 'pdp');

fprintf('\nTP4 Parte 2 - MU MIMO-OFDM Uplink e Downlink\n');
fprintf('channel_pdp.mat: %s\n', pdp_file);
fprintf('channel_gen.m:   %s\n\n', which('channel_gen'));
fprintf('Nfft=%d, Nused=%d, Ncp=%d, Fs=%.2f MHz\n', p.Nfft, p.Nused, p.Ncp, p.Fs/1e6);
fprintf('Tu=%.2f us, Tg=%.2f us, Ts=%.2f us\n', p.Tu*1e6, p.Tg*1e6, p.Ts*1e6);
fprintf('Subportadoras ativas: %d a %d\n', p.active_idx(1), p.active_idx(end));
fprintf('Eb/N0 = -8:4:32 dB, K = %d, modulacao QPSK\n\n', K);

bits_siso = p.Nsym*p.Nused*kmod;
bits_mu   = p.Nsym*p.Nused*kmod*K;
fprintf('Resolucao sem erros observados: SISO %.3e, MU-MIMO %.3e\n\n', 1/bits_siso, 1/bits_mu);

%% Simulacoes
fprintf('SISO OFDM de referencia\n');
[ber_siso, stats_siso] = sim_siso_ofdm(M, EbN0, pdp, p);

fprintf('\nUplink: 2 utilizadores -> BS com 2 Rx\n');
[ul_2rx_zf, ul_2rx_mmse, stats_ul_2rx] = sim_uplink_mu(M, EbN0, pdp, p, K, 2);

fprintf('\nUplink: 2 utilizadores -> BS com 4 Rx\n');
[ul_4rx_zf, ul_4rx_mmse, stats_ul_4rx] = sim_uplink_mu(M, EbN0, pdp, p, K, 4);

fprintf('\nDownlink: BS com 2 Tx -> 2 utilizadores\n');
[dl_2tx_zf, dl_2tx_mmse, stats_dl_2tx] = sim_downlink_mu(M, EbN0, pdp, p, K, 2);

fprintf('\nDownlink: BS com 4 Tx -> 2 utilizadores\n');
[dl_4tx_zf, dl_4tx_mmse, stats_dl_4tx] = sim_downlink_mu(M, EbN0, pdp, p, K, 4);

%% Tabelas deixadas no workspace
T_siso = table(EbN0(:), ber_siso(:), stats_siso.Nerr(:), stats_siso.Nbits(:), 1./stats_siso.Nbits(:), stats_siso.Nsym_used(:), ...
    'VariableNames', {'EbN0_dB','BER_SISO','Erros','Bits','Resolucao','N_OFDM'});

T_ul = table(EbN0(:), ...
    ul_2rx_zf(:), stats_ul_2rx.Nerr_zf(:), ul_2rx_mmse(:), stats_ul_2rx.Nerr_mmse(:), stats_ul_2rx.Nbits(:), stats_ul_2rx.Nsym_used(:), ...
    ul_4rx_zf(:), stats_ul_4rx.Nerr_zf(:), ul_4rx_mmse(:), stats_ul_4rx.Nerr_mmse(:), stats_ul_4rx.Nbits(:), stats_ul_4rx.Nsym_used(:), ...
    'VariableNames', {'EbN0_dB','BER_UL_2Rx_ZF','Erros_UL_2Rx_ZF','BER_UL_2Rx_MMSE','Erros_UL_2Rx_MMSE','Bits_UL_2Rx','N_OFDM_UL_2Rx', ...
                      'BER_UL_4Rx_ZF','Erros_UL_4Rx_ZF','BER_UL_4Rx_MMSE','Erros_UL_4Rx_MMSE','Bits_UL_4Rx','N_OFDM_UL_4Rx'});

T_dl = table(EbN0(:), ...
    dl_2tx_zf(:), stats_dl_2tx.Nerr_zf(:), dl_2tx_mmse(:), stats_dl_2tx.Nerr_mmse(:), stats_dl_2tx.Nbits(:), stats_dl_2tx.Nsym_used(:), ...
    dl_4tx_zf(:), stats_dl_4tx.Nerr_zf(:), dl_4tx_mmse(:), stats_dl_4tx.Nerr_mmse(:), stats_dl_4tx.Nbits(:), stats_dl_4tx.Nsym_used(:), ...
    'VariableNames', {'EbN0_dB','BER_DL_2Tx_ZF','Erros_DL_2Tx_ZF','BER_DL_2Tx_MMSE','Erros_DL_2Tx_MMSE','Bits_DL_2Tx','N_OFDM_DL_2Tx', ...
                      'BER_DL_4Tx_ZF','Erros_DL_4Tx_ZF','BER_DL_4Tx_MMSE','Erros_DL_4Tx_MMSE','Bits_DL_4Tx','N_OFDM_DL_4Tx'});

T_mmse = table(EbN0(:), ul_2rx_mmse(:), ul_4rx_mmse(:), dl_2tx_mmse(:), dl_4tx_mmse(:), ...
    'VariableNames', {'EbN0_dB','UL_2Rx_MMSE','UL_4Rx_MMSE','DL_2Tx_MMSE','DL_4Tx_MMSE'});

disp(T_siso);
disp(T_ul);
disp(T_dl);
disp(T_mmse);

%% Figura principal da Parte 2
figure('Name','Parte 2 - ZF e MMSE em uplink e downlink','Color','w');
tiledlayout(2,1,'TileSpacing','compact','Padding','compact');

nexttile;
plot_ber(EbN0, [ul_2rx_zf ul_2rx_mmse ul_4rx_zf ul_4rx_mmse], ...
    {'2x2 MIMO ZF','2x2 MIMO MMSE','2x4 MIMO ZF','2x4 MIMO MMSE'}, ...
    'Uplink: ZF/MMSE com BS de 2 Rx e 4 Rx', p.berFloor);

nexttile;
plot_ber(EbN0, [dl_2tx_zf dl_2tx_mmse dl_4tx_zf dl_4tx_mmse], ...
    {'2x2 MIMO ZF','2x2 MIMO MMSE','2x4 MIMO ZF','2x4 MIMO MMSE'}, ...
    'Downlink: ZF/MMSE com BS de 2 Tx e 4 Tx', p.berFloor);

%% Figuras pedidas com a referencia SISO
figure('Name','Parte 2 - Uplink com referencia SISO','Color','w');
plot_ber(EbN0, [ul_2rx_zf ul_2rx_mmse ul_4rx_zf ul_4rx_mmse ber_siso], ...
    {'UL 2Rx ZF','UL 2Rx MMSE','UL 4Rx ZF','UL 4Rx MMSE','SISO OFDM'}, ...
    'Uplink MU-MIMO e SISO de referencia', p.berFloor);

figure('Name','Parte 2 - Downlink com referencia SISO','Color','w');
plot_ber(EbN0, [dl_2tx_zf dl_2tx_mmse dl_4tx_zf dl_4tx_mmse ber_siso], ...
    {'DL 2Tx ZF','DL 2Tx MMSE','DL 4Tx ZF','DL 4Tx MMSE','SISO OFDM'}, ...
    'Downlink MU-MIMO e SISO de referencia', p.berFloor);

%% Grafico complementar: eficiencia espectral util aproximada
eta_ofdm = (p.Nused/p.Nfft)*(p.Tu/p.Ts);
eta_siso_bruta = log2(M)*eta_ofdm;
eta_mu_bruta   = K*log2(M)*eta_ofdm;

eta_siso = eta_siso_bruta*(1 - ber_siso);
eta_ul_2rx = eta_mu_bruta*(1 - ul_2rx_mmse);
eta_ul_4rx = eta_mu_bruta*(1 - ul_4rx_mmse);
eta_dl_2tx = eta_mu_bruta*(1 - dl_2tx_mmse);
eta_dl_4tx = eta_mu_bruta*(1 - dl_4tx_mmse);

T_eta = table(EbN0(:), eta_siso(:), eta_ul_2rx(:), eta_ul_4rx(:), eta_dl_2tx(:), eta_dl_4tx(:), ...
    'VariableNames', {'EbN0_dB','SISO','UL_2Rx_MMSE','UL_4Rx_MMSE','DL_2Tx_MMSE','DL_4Tx_MMSE'});
disp(T_eta);

figure('Name','Parte 2 - Eficiencia espectral util','Color','w');
tiledlayout(2,1,'TileSpacing','compact','Padding','compact');

nexttile;
plot(EbN0, eta_siso, '-o', 'LineWidth',1.4, 'MarkerSize',5); hold on;
plot(EbN0, eta_ul_2rx, '-s', 'LineWidth',1.4, 'MarkerSize',5);
plot(EbN0, eta_ul_4rx, '-^', 'LineWidth',1.4, 'MarkerSize',5);
grid on; box on;
xlabel('E_b/N_0 (dB)'); ylabel('\eta_{util} (bit/s/Hz)');
title('Uplink: BS com 2 Rx e 4 Rx');
xlim([min(EbN0) max(EbN0)]);
legend({'SISO OFDM','UL 2U->2Rx MMSE','UL 2U->4Rx MMSE'}, 'Location','southeast');

nexttile;
plot(EbN0, eta_siso, '-o', 'LineWidth',1.4, 'MarkerSize',5); hold on;
plot(EbN0, eta_dl_2tx, '-s', 'LineWidth',1.4, 'MarkerSize',5);
plot(EbN0, eta_dl_4tx, '-^', 'LineWidth',1.4, 'MarkerSize',5);
grid on; box on;
xlabel('E_b/N_0 (dB)'); ylabel('\eta_{util} (bit/s/Hz)');
title('Downlink: BS com 2 Tx e 4 Tx');
xlim([min(EbN0) max(EbN0)]);
legend({'SISO OFDM','DL 2Tx->2U MMSE','DL 4Tx->2U MMSE'}, 'Location','southeast');

fprintf('\nParte 2 concluida. As figuras nao foram guardadas em disco.\n');

%% Funcoes locais
function [ber, stats] = sim_siso_ofdm(M, EbN0, pdp, p)
kmod = log2(M);
ber = zeros(numel(EbN0),1);
stats = init_stats(numel(EbN0));

for ie = 1:numel(EbN0)
    N0 = 1/(kmod*10^(EbN0(ie)/10));
    nerr = 0;
    nbits = 0;

    for ns = 1:p.Nsym
        bits = randi([0 1], p.Nused*kmod, 1);
        s = qammod(bits, M, 'InputType','bit', 'UnitAveragePower',true);
        H = siso_channel(pdp, p);
        y = H.*s + sqrt(N0/2)*(randn(p.Nused,1) + 1i*randn(p.Nused,1));
        shat = y./safe_den(H);
        bhat = qamdemod(shat, M, 'OutputType','bit', 'UnitAveragePower',true);

        nerr = nerr + sum(bits ~= bhat(:));
        nbits = nbits + numel(bits);
        if ns >= p.minSym && nerr >= p.minErr
            break;
        end
    end

    ber(ie) = nerr/nbits;
    stats.Nerr(ie) = nerr;
    stats.Nbits(ie) = nbits;
    stats.Nsym_used(ie) = ns;
    fprintf('  SISO, Eb/N0=%4.1f dB -> %.4e  (%d OFDM)\n', EbN0(ie), ber(ie), ns);
end
end

function [ber_zf, ber_mmse, stats] = sim_uplink_mu(M, EbN0, pdp, p, K, Mr)
kmod = log2(M);
ber_zf = zeros(numel(EbN0),1);
ber_mmse = zeros(numel(EbN0),1);
stats = init_stats_mu(numel(EbN0));

for ie = 1:numel(EbN0)
    N0 = 1/(kmod*10^(EbN0(ie)/10));
    nerr_zf = 0;
    nerr_mmse = 0;
    nbits = 0;

    for ns = 1:p.Nsym
        bits = randi([0 1], p.Nused*kmod, K);
        S = zeros(p.Nused, K);
        for u = 1:K
            S(:,u) = qammod(bits(:,u), M, 'InputType','bit', 'UnitAveragePower',true);
        end

        H = zeros(p.Nused, Mr, K);
        for rx = 1:Mr
            for u = 1:K
                H(:,rx,u) = siso_channel(pdp, p);
            end
        end

        Shat_zf = zeros(p.Nused, K);
        Shat_mmse = zeros(p.Nused, K);

        for sc = 1:p.Nused
            Hk = squeeze(H(sc,:,:));
            sk = S(sc,:).';
            yk = Hk*sk + sqrt(N0/2)*(randn(Mr,1) + 1i*randn(Mr,1));

            W_zf = pinv(Hk);
            W_mmse = (Hk'*Hk + N0*eye(K))\Hk';

            Shat_zf(sc,:) = (W_zf*yk).';
            Shat_mmse(sc,:) = (W_mmse*yk).';
        end

        bits_zf = zeros(size(bits));
        bits_mmse = zeros(size(bits));
        for u = 1:K
            bits_zf(:,u) = qamdemod(Shat_zf(:,u), M, 'OutputType','bit', 'UnitAveragePower',true);
            bits_mmse(:,u) = qamdemod(Shat_mmse(:,u), M, 'OutputType','bit', 'UnitAveragePower',true);
        end

        nerr_zf = nerr_zf + sum(bits(:) ~= bits_zf(:));
        nerr_mmse = nerr_mmse + sum(bits(:) ~= bits_mmse(:));
        nbits = nbits + numel(bits);

        if ns >= p.minSym && nerr_zf >= p.minErr && nerr_mmse >= p.minErr
            break;
        end
    end

    ber_zf(ie) = nerr_zf/nbits;
    ber_mmse(ie) = nerr_mmse/nbits;
    stats.Nerr_zf(ie) = nerr_zf;
    stats.Nerr_mmse(ie) = nerr_mmse;
    stats.Nbits(ie) = nbits;
    stats.Nsym_used(ie) = ns;

    fprintf('  UL 2U->%dRx, Eb/N0=%4.1f dB -> ZF %.4e, MMSE %.4e  (%d OFDM)\n', ...
        Mr, EbN0(ie), ber_zf(ie), ber_mmse(ie), ns);
end
end

function [ber_zf, ber_mmse, stats] = sim_downlink_mu(M, EbN0, pdp, p, K, Mt)
kmod = log2(M);
ber_zf = zeros(numel(EbN0),1);
ber_mmse = zeros(numel(EbN0),1);
stats = init_stats_mu(numel(EbN0));

for ie = 1:numel(EbN0)
    N0 = 1/(kmod*10^(EbN0(ie)/10));
    nerr_zf = 0;
    nerr_mmse = 0;
    nbits = 0;

    for ns = 1:p.Nsym
        bits = randi([0 1], p.Nused*kmod, K);
        S = zeros(p.Nused, K);
        for u = 1:K
            S(:,u) = qammod(bits(:,u), M, 'InputType','bit', 'UnitAveragePower',true);
        end

        H = zeros(p.Nused, K, Mt);
        for u = 1:K
            for tx = 1:Mt
                H(:,u,tx) = siso_channel(pdp, p);
            end
        end

        Shat_zf = zeros(p.Nused, K);
        Shat_mmse = zeros(p.Nused, K);

        for sc = 1:p.Nused
            Hk = squeeze(H(sc,:,:));
            sk = S(sc,:).';
            noise = sqrt(N0/2)*(randn(K,1) + 1i*randn(K,1));

            P_zf = Hk'/(Hk*Hk' + 1e-12*eye(K));
            P_zf = normalize_precoder(P_zf, K);
            y_zf = Hk*P_zf*sk + noise;
            g_zf = safe_den(diag(Hk*P_zf));
            Shat_zf(sc,:) = (y_zf./g_zf).';

            P_mmse = Hk'/(Hk*Hk' + N0*eye(K));
            P_mmse = normalize_precoder(P_mmse, K);
            y_mmse = Hk*P_mmse*sk + noise;
            g_mmse = safe_den(diag(Hk*P_mmse));
            Shat_mmse(sc,:) = (y_mmse./g_mmse).';
        end

        bits_zf = zeros(size(bits));
        bits_mmse = zeros(size(bits));
        for u = 1:K
            bits_zf(:,u) = qamdemod(Shat_zf(:,u), M, 'OutputType','bit', 'UnitAveragePower',true);
            bits_mmse(:,u) = qamdemod(Shat_mmse(:,u), M, 'OutputType','bit', 'UnitAveragePower',true);
        end

        nerr_zf = nerr_zf + sum(bits(:) ~= bits_zf(:));
        nerr_mmse = nerr_mmse + sum(bits(:) ~= bits_mmse(:));
        nbits = nbits + numel(bits);

        if ns >= p.minSym && nerr_zf >= p.minErr && nerr_mmse >= p.minErr
            break;
        end
    end

    ber_zf(ie) = nerr_zf/nbits;
    ber_mmse(ie) = nerr_mmse/nbits;
    stats.Nerr_zf(ie) = nerr_zf;
    stats.Nerr_mmse(ie) = nerr_mmse;
    stats.Nbits(ie) = nbits;
    stats.Nsym_used(ie) = ns;

    fprintf('  DL %dTx->2U, Eb/N0=%4.1f dB -> ZF %.4e, MMSE %.4e  (%d OFDM)\n', ...
        Mt, EbN0(ie), ber_zf(ie), ber_mmse(ie), ns);
end
end

function H = siso_channel(pdp, p)
[~, Hf] = channel_gen(pdp, p.Fs, p.Nfft);
Hf = fftshift(Hf(:));
H = Hf(p.active_idx);
end

function Pn = normalize_precoder(P, K)
power_tx = real(trace(P*P'));
if power_tx < 1e-12
    Pn = P;
else
    Pn = sqrt(K/power_tx)*P;
end
end

function d = safe_den(d)
d(abs(d) < 1e-12) = 1e-12;
end

function stats = init_stats(N)
stats.Nerr = zeros(N,1);
stats.Nbits = zeros(N,1);
stats.Nsym_used = zeros(N,1);
end

function stats = init_stats_mu(N)
stats.Nerr_zf = zeros(N,1);
stats.Nerr_mmse = zeros(N,1);
stats.Nbits = zeros(N,1);
stats.Nsym_used = zeros(N,1);
end

function plot_ber(EbN0, B, leg, tit, floorVal)
mk = {'-o','-s','-d','-^','-v','-x'};
hold on;
for c = 1:size(B,2)
    semilogy(EbN0, max(B(:,c), floorVal), mk{1+mod(c-1,numel(mk))}, ...
        'LineWidth', 1.4, 'MarkerSize', 5);
end
grid on; box on;
xlabel('E_b/N_0 (dB)');
ylabel('BER');
title(tit);
xlim([min(EbN0) max(EbN0)]);
ylim([floorVal 1]);
legend(leg, 'Location','southwest');
end

function add_project_paths()
script_dir = fileparts(mfilename('fullpath'));
if isempty(script_dir), script_dir = pwd; end
[parent_dir, ~] = fileparts(script_dir);
addpath(script_dir);
addpath(fullfile(script_dir, 'Matlab'));
addpath(parent_dir);
addpath(fullfile(parent_dir, 'Matlab'));
end

function f = find_local_file(name)
f = '';
script_dir = fileparts(mfilename('fullpath'));
if isempty(script_dir), script_dir = pwd; end
[parent_dir, ~] = fileparts(script_dir);
try_dirs = {pwd, script_dir, fullfile(script_dir,'Matlab'), parent_dir, fullfile(parent_dir,'Matlab')};
for k = 1:numel(try_dirs)
    cand = fullfile(try_dirs{k}, name);
    if exist(cand, 'file') == 2
        f = cand;
        return;
    end
end
f = which(name);
end
