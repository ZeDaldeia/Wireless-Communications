% TP4 - Comunicacoes sem Fios
% Parte 1 - SU MIMO-OFDM 2x2 com SVD
% Aluno: Ricardo Ferreira - 103425
%
% As simulacoes sao feitas diretamente no dominio da frequencia.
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

p.Nsym          = 1e4;      % maximo de simbolos OFDM por ponto
p.Nsym_no_noise = 200;      % verificacao sem ruido
p.minSym        = 500;      % minimo antes de poder parar
p.minErr        = 1000;     % paragem antecipada em BER alta
p.berFloor      = 1e-6;     % apenas para desenhar em escala logaritmica

EbN0_qpsk = -6:2:20;
EbN0_qam  = 0:4:32;
M_qpsk    = 4;
M_list    = [16 64 128];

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

fprintf('\nTP4 Parte 1 - SU MIMO-OFDM 2x2 com SVD\n');
fprintf('channel_pdp.mat: %s\n', pdp_file);
fprintf('channel_gen.m:   %s\n\n', which('channel_gen'));
fprintf('Nfft=%d, Nused=%d, Ncp=%d, Fs=%.2f MHz\n', p.Nfft, p.Nused, p.Ncp, p.Fs/1e6);
fprintf('Tu=%.2f us, Tg=%.2f us, Ts=%.2f us\n', p.Tu*1e6, p.Tg*1e6, p.Ts*1e6);
fprintf('Subportadoras ativas: %d a %d\n\n', p.active_idx(1), p.active_idx(end));

%% QPSK: verificacao sem ruido
fprintf('Verificacao sem ruido - QPSK\n');
p.Nsym_now = p.Nsym_no_noise;
[ber0_s1, ber0_s2, ber0_avg, stats0] = sim_svd_2x2(M_qpsk, 0, pdp, p, false);

T_sem_ruido = table(ber0_s1, ber0_s2, ber0_avg, ...
    stats0.Nerr_s1, stats0.Nerr_s2, stats0.Nbits_s1, stats0.Nbits_s2, stats0.Nsym_used, ...
    'VariableNames', {'BER_S1','BER_S2','BER_media','Erros_S1','Erros_S2','Bits_S1','Bits_S2','N_OFDM'});
disp(T_sem_ruido);

%% QPSK: SVD 2x2 e comparacoes
fprintf('Simulacao QPSK com ruido\n');
p.Nsym_now = p.Nsym;
[ber_s1_qpsk, ber_s2_qpsk, ber_avg_qpsk, stats_svd_qpsk] = sim_svd_2x2(M_qpsk, EbN0_qpsk, pdp, p, true);
[ber_siso_qpsk, stats_siso_qpsk] = sim_siso_ofdm(M_qpsk, EbN0_qpsk, pdp, p);
[ber_mrc_qpsk, stats_mrc_qpsk] = sim_mrc_ofdm_1x2(M_qpsk, EbN0_qpsk, pdp, p);
[ber_alamouti_qpsk, stats_alamouti_qpsk] = sim_alamouti_2x1(M_qpsk, EbN0_qpsk, pdp, p);

T_qpsk_streams = table(EbN0_qpsk(:), ...
    ber_s1_qpsk(:), stats_svd_qpsk.Nerr_s1(:), stats_svd_qpsk.Nbits_s1(:), ...
    ber_s2_qpsk(:), stats_svd_qpsk.Nerr_s2(:), stats_svd_qpsk.Nbits_s2(:), ...
    ber_avg_qpsk(:), stats_svd_qpsk.Nerr_avg(:), stats_svd_qpsk.Nbits_avg(:), stats_svd_qpsk.Nsym_used(:), ...
    'VariableNames', {'EbN0_dB','BER_S1','Erros_S1','Bits_S1','BER_S2','Erros_S2','Bits_S2','BER_media','Erros_media','Bits_media','N_OFDM'});

T_qpsk_comparacao = table(EbN0_qpsk(:), ...
    ber_avg_qpsk(:), ber_siso_qpsk(:), ber_mrc_qpsk(:), ber_alamouti_qpsk(:), ...
    stats_svd_qpsk.Nbits_avg(:), stats_siso_qpsk.Nbits(:), stats_mrc_qpsk.Nbits(:), stats_alamouti_qpsk.Nbits(:), ...
    'VariableNames', {'EbN0_dB','BER_2x2_SVD_media','BER_SISO','BER_MRC_1x2','BER_Alamouti_2x1','Bits_SVD','Bits_SISO','Bits_MRC','Bits_Alamouti'});

disp(T_qpsk_streams);
disp(T_qpsk_comparacao);

figure('Name','Parte 1 - QPSK - streams SVD','Color','w');
plot_ber(EbN0_qpsk, [ber_s1_qpsk ber_s2_qpsk ber_avg_qpsk], ...
    {'2x2 MIMO S1','2x2 MIMO S2','2x2 MIMO Average'}, ...
    'QPSK: BER por stream no sistema 2x2 MIMO SVD', p.berFloor);

figure('Name','Parte 1 - QPSK - comparacao','Color','w');
plot_ber(EbN0_qpsk, [ber_avg_qpsk ber_siso_qpsk ber_mrc_qpsk ber_alamouti_qpsk], ...
    {'2x2 MIMO Average','SISO OFDM','MRC OFDM 1x2','MIMO 2x1 Alamouti'}, ...
    'QPSK: 2x2 MIMO Average vs SISO, MRC e Alamouti', p.berFloor);

%% 16-QAM, 64-QAM e 128-QAM
T_modulacoes = table();

for im = 1:numel(M_list)
    M = M_list(im);
    fprintf('Simulacao %d-QAM\n', M);

    [~, ~, ber_mimo_avg, stats_svd] = sim_svd_2x2(M, EbN0_qam, pdp, p, true);
    [ber_siso, stats_siso] = sim_siso_ofdm(M, EbN0_qam, pdp, p);
    [ber_mrc, stats_mrc] = sim_mrc_ofdm_1x2(M, EbN0_qam, pdp, p);
    [ber_alamouti, stats_alamouti] = sim_alamouti_2x1(M, EbN0_qam, pdp, p);

    T_aux = table(repmat(M, numel(EbN0_qam), 1), EbN0_qam(:), ...
        ber_mimo_avg(:), ber_siso(:), ber_mrc(:), ber_alamouti(:), ...
        stats_svd.Nbits_avg(:), stats_siso.Nbits(:), stats_mrc.Nbits(:), stats_alamouti.Nbits(:), ...
        'VariableNames', {'M','EbN0_dB','BER_2x2_SVD_media','BER_SISO','BER_MRC_1x2','BER_Alamouti_2x1','Bits_SVD','Bits_SISO','Bits_MRC','Bits_Alamouti'});
    if im == 1
        T_modulacoes = T_aux;
    else
        T_modulacoes = [T_modulacoes; T_aux]; %#ok<AGROW>
    end

    figure('Name',sprintf('Parte 1 - %d-QAM - comparacao', M),'Color','w');
    plot_ber(EbN0_qam, [ber_mimo_avg ber_siso ber_mrc ber_alamouti], ...
        {'2x2 MIMO Average','SISO OFDM','MRC OFDM 1x2','MIMO 2x1 Alamouti'}, ...
        sprintf('%d-QAM: 2x2 MIMO Average vs SISO, MRC e Alamouti', M), p.berFloor);
end

disp(T_modulacoes);
fprintf('\nParte 1 concluida. As figuras nao foram guardadas em disco.\n');

%% Funcoes locais
function [ber_s1, ber_s2, ber_avg, stats] = sim_svd_2x2(M, EbN0, pdp, p, use_noise)
kmod = log2(M);
NEb = numel(EbN0);
ber_s1 = zeros(NEb,1);
ber_s2 = zeros(NEb,1);
ber_avg = zeros(NEb,1);
stats = init_stats_svd(NEb);

for ie = 1:NEb
    if use_noise
        N0 = 1/(kmod*10^(EbN0(ie)/10));
    else
        N0 = 0;
    end

    nerr1 = 0; nerr2 = 0;
    nbits1 = 0; nbits2 = 0;

    for ns = 1:p.Nsym_now
        bits1 = randi([0 1], p.Nused*kmod, 1);
        bits2 = randi([0 1], p.Nused*kmod, 1);

        s1 = qammod(bits1, M, 'InputType','bit', 'UnitAveragePower',true);
        s2 = qammod(bits2, M, 'InputType','bit', 'UnitAveragePower',true);

        H = mimo_channel(pdp, p, 2, 2);
        shat1 = zeros(p.Nused,1);
        shat2 = zeros(p.Nused,1);

        for sc = 1:p.Nused
            Hk = squeeze(H(sc,:,:));
            sk = [s1(sc); s2(sc)];

            [U,D,V] = svd(Hk);
            sigma = diag(D);
            sigma(abs(sigma) < 1e-12) = 1e-12;

            xk = V*sk;
            yk = Hk*xk;
            if use_noise
                yk = yk + sqrt(N0/2)*(randn(2,1) + 1i*randn(2,1));
            end

            zk = U'*yk;
            shatk = zk./sigma;
            shat1(sc) = shatk(1);
            shat2(sc) = shatk(2);
        end

        bhat1 = qamdemod(shat1, M, 'OutputType','bit', 'UnitAveragePower',true);
        bhat2 = qamdemod(shat2, M, 'OutputType','bit', 'UnitAveragePower',true);

        nerr1 = nerr1 + sum(bits1 ~= bhat1(:));
        nerr2 = nerr2 + sum(bits2 ~= bhat2(:));
        nbits1 = nbits1 + numel(bits1);
        nbits2 = nbits2 + numel(bits2);

        if use_noise && ns >= p.minSym && nerr1 >= p.minErr && nerr2 >= p.minErr
            break;
        end
    end

    ber_s1(ie) = nerr1/nbits1;
    ber_s2(ie) = nerr2/nbits2;
    ber_avg(ie) = (nerr1+nerr2)/(nbits1+nbits2);

    stats.Nerr_s1(ie) = nerr1;
    stats.Nerr_s2(ie) = nerr2;
    stats.Nerr_avg(ie) = nerr1+nerr2;
    stats.Nbits_s1(ie) = nbits1;
    stats.Nbits_s2(ie) = nbits2;
    stats.Nbits_avg(ie) = nbits1+nbits2;
    stats.Nsym_used(ie) = ns;

    if use_noise
        fprintf('  SVD 2x2, M=%3d, Eb/N0=%4.1f dB -> S1 %.4e, S2 %.4e, media %.4e  (%d OFDM)\n', ...
            M, EbN0(ie), ber_s1(ie), ber_s2(ie), ber_avg(ie), ns);
    end
end
end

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
    fprintf('  SISO, M=%3d, Eb/N0=%4.1f dB -> %.4e  (%d OFDM)\n', M, EbN0(ie), ber(ie), ns);
end
end

function [ber, stats] = sim_mrc_ofdm_1x2(M, EbN0, pdp, p)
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

        H = zeros(p.Nused,2);
        Y = zeros(p.Nused,2);
        for r = 1:2
            H(:,r) = siso_channel(pdp, p);
            Y(:,r) = H(:,r).*s + sqrt(N0/2)*(randn(p.Nused,1) + 1i*randn(p.Nused,1));
        end

        shat = sum(conj(H).*Y, 2)./safe_den(sum(abs(H).^2, 2));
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
    fprintf('  MRC 1x2, M=%3d, Eb/N0=%4.1f dB -> %.4e  (%d OFDM)\n', M, EbN0(ie), ber(ie), ns);
end
end

function [ber, stats] = sim_alamouti_2x1(M, EbN0, pdp, p)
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

        x1 = zeros(p.Nused,1);
        x2 = zeros(p.Nused,1);
        for k = 1:2:p.Nused
            x1(k)   = s(k);
            x2(k)   = s(k+1);
            x1(k+1) = -conj(s(k+1));
            x2(k+1) =  conj(s(k));
        end

        h1 = siso_channel(pdp, p)/sqrt(2);
        h2 = siso_channel(pdp, p)/sqrt(2);
        y = h1.*x1 + h2.*x2 + sqrt(N0/2)*(randn(p.Nused,1) + 1i*randn(p.Nused,1));

        shat = zeros(p.Nused,1);
        for k = 1:2:p.Nused
            A = [h1(k) h2(k); conj(h2(k+1)) -conj(h1(k+1))];
            b = [y(k); conj(y(k+1))];
            sest = (A'*A + 1e-12*eye(2))\(A'*b);
            shat(k)   = sest(1);
            shat(k+1) = sest(2);
        end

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
    fprintf('  Alamouti 2x1, M=%3d, Eb/N0=%4.1f dB -> %.4e  (%d OFDM)\n', M, EbN0(ie), ber(ie), ns);
end
end

function H = mimo_channel(pdp, p, Nrx, Ntx)
H = zeros(p.Nused, Nrx, Ntx);
for rx = 1:Nrx
    for tx = 1:Ntx
        H(:,rx,tx) = siso_channel(pdp, p);
    end
end
end

function H = siso_channel(pdp, p)
[~, Hf] = channel_gen(pdp, p.Fs, p.Nfft);
Hf = fftshift(Hf(:));
H = Hf(p.active_idx);
end

function d = safe_den(d)
d(abs(d) < 1e-12) = 1e-12;
end

function stats = init_stats(N)
stats.Nerr = zeros(N,1);
stats.Nbits = zeros(N,1);
stats.Nsym_used = zeros(N,1);
end

function stats = init_stats_svd(N)
stats.Nerr_s1 = zeros(N,1);
stats.Nerr_s2 = zeros(N,1);
stats.Nerr_avg = zeros(N,1);
stats.Nbits_s1 = zeros(N,1);
stats.Nbits_s2 = zeros(N,1);
stats.Nbits_avg = zeros(N,1);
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
