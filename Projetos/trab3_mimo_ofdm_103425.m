function trab3_mimo_ofdm_103425
% Trabalho Pratico 3 - Comunicacoes sem Fios
% Aluno: Ricardo Ferreira 103425

clc;
close all;
rng(103425);

%% Parametros

Nfft  = 256;
Nused = 192;
Fs    = 3.84e6;
Tg    = 5.21e-6;

Tu      = Nfft/Fs;
Ts      = Tu + Tg;
Delta_f = Fs/Nfft;
Ncp     = round(Tg*Fs);

EbN0 = [0:2:24 25];
M_list = [4 16 64 128];

guard = (Nfft - Nused)/2;
active_idx = guard+1:Nfft-guard;

N_OFDM_SYM     = 1200;
min_bit_errors = 250;
ber_floor_plot = 1e-6;

load('channel_pdp.mat', 'pdp');

p.Nfft = Nfft;
p.Nused = Nused;
p.Fs = Fs;
p.Tu = Tu;
p.Tg = Tg;
p.Ts = Ts;
p.Delta_f = Delta_f;
p.Ncp = Ncp;
p.guard = guard;
p.active_idx = active_idx;
p.N_OFDM_SYM = N_OFDM_SYM;
p.min_bit_errors = min_bit_errors;

fprintf('\nTP3\n');
fprintf('Nfft = %d, Nused = %d, Fs = %.2f MHz, Ncp = %d\n', ...
    Nfft, Nused, Fs/1e6, Ncp);
fprintf('Tu = %.2f us, Tg = %.2f us, Ts = %.2f us, Delta_f = %.0f kHz\n', ...
    Tu*1e6, Tg*1e6, Ts*1e6, Delta_f/1e3);
fprintf('Subportadoras ativas: %d a %d\n', active_idx(1), active_idx(end));
fprintf('Eb/N0 = %s dB\n\n', mat2str(EbN0));

%% Simulacoes principais para QPSK

fprintf('AWGN 1x1, QPSK\n');
ber_awgn_qpsk = sim_awgn_ofdm(4, EbN0, p);

fprintf('\nSISO Rayleigh, QPSK\n');
ber_siso_qpsk = sim_siso_ofdm(4, EbN0, pdp, p);

fprintf('\n1x2 MRC, QPSK\n');
ber_mrc_1x2_qpsk = sim_mrc_ofdm(4, EbN0, pdp, p, 2);

fprintf('\nSFBC 2x1, QPSK\n');
ber_2x1_qpsk = sim_sfbc_ofdm(4, EbN0, pdp, p, 1, false);

fprintf('\nSFBC 2x1, QPSK, com H(k+1)=H(k)\n');
ber_2x1_equal_qpsk = sim_sfbc_ofdm(4, EbN0, pdp, p, 1, true);

fprintf('\nSFBC 2x2, QPSK\n');
ber_2x2_qpsk = sim_sfbc_ofdm(4, EbN0, pdp, p, 2, false);

fprintf('\nSFBC 2x8, QPSK\n');
ber_2x8_qpsk = sim_sfbc_ofdm(4, EbN0, pdp, p, 8, false);

%% Modulacoes em 2x1 e 2x2

ber_mod_2x1 = zeros(numel(EbN0), numel(M_list));
ber_mod_2x2 = zeros(numel(EbN0), numel(M_list));

ber_mod_2x1(:,1) = ber_2x1_qpsk;
ber_mod_2x2(:,1) = ber_2x2_qpsk;

for im = 2:numel(M_list)

    M = M_list(im);

    fprintf('\nSFBC 2x1, %d-QAM\n', M);
    ber_mod_2x1(:,im) = sim_sfbc_ofdm(M, EbN0, pdp, p, 1, false);

    fprintf('\nSFBC 2x2, %d-QAM\n', M);
    ber_mod_2x2(:,im) = sim_sfbc_ofdm(M, EbN0, pdp, p, 2, false);

end

%% Tabela resumo no terminal

fprintf('\nResumo QPSK\n');

T = table(EbN0(:), ber_awgn_qpsk, ber_siso_qpsk, ber_mrc_1x2_qpsk, ...
    ber_2x1_qpsk, ber_2x1_equal_qpsk, ber_2x2_qpsk, ber_2x8_qpsk, ...
    'VariableNames', {'EbN0_dB', 'AWGN_1x1', 'SISO', 'MRC_1x2', ...
    'SFBC_2x1', 'SFBC_2x1_Higual', 'SFBC_2x2', 'SFBC_2x8'});

disp(T);

%% Figuras

plot_ber(EbN0, ...
    [ber_awgn_qpsk ber_siso_qpsk ber_mrc_1x2_qpsk ber_2x1_qpsk ber_2x2_qpsk], ...
    {'AWGN 1x1', 'SISO', '1x2 MRC', '2x1 SFBC', '2x2 SFBC'}, ...
    'QPSK: AWGN, SISO, MRC, 2x1 e 2x2', ber_floor_plot);

plot_ber(EbN0, ...
    [ber_mrc_1x2_qpsk ber_2x1_qpsk], ...
    {'1x2 MRC', '2x1 SFBC'}, ...
    'QPSK: 1x2 MRC vs 2x1 SFBC', ber_floor_plot);

plot_ber(EbN0, ...
    [ber_2x1_qpsk ber_2x1_equal_qpsk], ...
    {'2x1 normal', '2x1 com H(k+1)=H(k)'}, ...
    'QPSK: efeito de H(k+1)=H(k)', ber_floor_plot);

plot_ber(EbN0, ...
    ber_mod_2x1, ...
    {'4-QAM', '16-QAM', '64-QAM', '128-QAM'}, ...
    'SFBC 2x1: efeito da ordem da modulacao', ber_floor_plot);

plot_ber(EbN0, ...
    ber_mod_2x2, ...
    {'4-QAM', '16-QAM', '64-QAM', '128-QAM'}, ...
    'SFBC 2x2: efeito da ordem da modulacao', ber_floor_plot);

plot_ber(EbN0, ...
    [ber_siso_qpsk ber_2x1_qpsk ber_2x2_qpsk ber_2x8_qpsk], ...
    {'SISO', '2x1 SFBC', '2x2 SFBC', '2x8 SFBC'}, ...
    'QPSK: SISO, 2x1, 2x2 e 2x8', ber_floor_plot);

fprintf('\nSimulacao concluida.\n\n');

end

%% Funcoes de simulacao

function ber = sim_awgn_ofdm(M, EbN0, p)
% AWGN

kmod = log2(M);                 % Numero de bits por simbolo QAM
ber = zeros(numel(EbN0),1);     % BER estimada para cada valor de Eb/N0

for ie = 1:numel(EbN0)

    EbN0lin = 10^(EbN0(ie)/10); % Conversao de Eb/N0 de dB para escala linear
    N0 = 1/(kmod*EbN0lin);      % Potencia de ruido por simbolo QAM normalizado
    noise_var_time = N0/p.Nfft; % Ajuste do ruido para a escala FFT/IFFT do MATLAB

    nerr = 0;                   % Contador de bits errados
    ntot = 0;                   % Contador de bits transmitidos

    for n = 1:p.N_OFDM_SYM

        bits = randi([0 1], p.Nused*kmod, 1);                                % Bits transmitidos no simbolo OFDM
        s = qammod(bits, M, 'InputType', 'bit', 'UnitAveragePower', true);   % Modulacao M-QAM

        xcp = ofdm_tx(s, p);                                                 % Geracao do simbolo OFDM com prefixo ciclico

        w = sqrt(noise_var_time/2)*(randn(size(xcp)) + 1i*randn(size(xcp))); % Ruido AWGN complexo
        y = xcp + w;                                                         % Canal AWGN

        sh = ofdm_rx(y, p);                                                  % Recetor OFDM
        bh = qamdemod(sh, M, 'OutputType', 'bit', 'UnitAveragePower', true); % Desmodulacao QAM

        nerr = nerr + sum(bits ~= bh(:));                                    % Atualizacao do numero de erros
        ntot = ntot + numel(bits);                                           % Atualizacao do numero de bits

        if nerr >= p.min_bit_errors && n >= 200                              % Criterio de paragem estatistico, se atingir os 250 erros nao vale a pena continuar a simular
            break;
        end
    end

    ber(ie) = nerr/ntot;                                                     % BER para este Eb/N0
    fprintf('  %2d dB -> %.4e  (%d simbolos OFDM)\n', EbN0(ie), ber(ie), n);

end

end

function ber = sim_siso_ofdm(M, EbN0, pdp, p)
% Simula OFDM SISO Rayleigh multipath

kmod = log2(M);
ber = zeros(numel(EbN0),1);

for ie = 1:numel(EbN0)

    EbN0lin = 10^(EbN0(ie)/10);
    N0 = 1/(kmod*EbN0lin);
    noise_var_time = N0/p.Nfft;

    nerr = 0;
    ntot = 0;

    for n = 1:p.N_OFDM_SYM

        bits = randi([0 1], p.Nused*kmod, 1);                                % Bits a transmitir
        s = qammod(bits, M, 'InputType', 'bit', 'UnitAveragePower', true);   % Simbolos QAM

        xcp = ofdm_tx(s, p);                                                 % Sinal OFDM transmitido

        [ht, hf] = channel_gen(pdp, p.Fs, p.Nfft);                           % Canal no tempo e na frequencia
        H = get_active_h(hf, p);                                             % Canal nas subportadoras ativas

        y = conv_s_h(xcp.', ht.', pdp, p.Nfft, p.Fs, p.Tg).';                % Propagacao no canal multipercurso
        y = y(:);                                                            % Vetor coluna

        w = sqrt(noise_var_time/2)*(randn(size(y)) + 1i*randn(size(y)));     % Ruido no dominio do tempo
        y = y + w;                                                           % Sinal recebido com ruido

        Y = ofdm_rx(y, p);                                                   % Recetor OFDM
        sh = Y ./ (H(:) + eps);                                              % Equalizacao por subportadora

        bh = qamdemod(sh, M, 'OutputType', 'bit', 'UnitAveragePower', true); % Desmodulacao

        nerr = nerr + sum(bits ~= bh(:));                                    % Erros acumulados
        ntot = ntot + numel(bits);                                           % Bits acumulados

        if nerr >= p.min_bit_errors && n >= 200
            break;
        end
    end

    ber(ie) = nerr/ntot;
    fprintf('  %2d dB -> %.4e  (%d simbolos OFDM)\n', EbN0(ie), ber(ie), n);

end

end

function ber = sim_mrc_ofdm(M, EbN0, pdp, p, Nrx)
% Simula OFDM 1xM com combinacao MRC

kmod = log2(M);
ber = zeros(numel(EbN0),1);

for ie = 1:numel(EbN0)

    EbN0lin = 10^(EbN0(ie)/10);
    N0 = 1/(kmod*EbN0lin);
    noise_var_time = N0/p.Nfft;

    nerr = 0;
    ntot = 0;

    for n = 1:p.N_OFDM_SYM

        bits = randi([0 1], p.Nused*kmod, 1);
        s = qammod(bits, M, 'InputType', 'bit', 'UnitAveragePower', true);

        xcp = ofdm_tx(s, p);

        Y = zeros(p.Nused, Nrx);   % Sinais recebidos por subportadora e antena
        H = zeros(p.Nused, Nrx);   % Canais por subportadora e antena

        for r = 1:Nrx

            [ht, hf] = channel_gen(pdp, p.Fs, p.Nfft);                       % Canal independente para a antena r
            H(:,r) = get_active_h(hf, p);                                    % Resposta em frequencia ativa

            y = conv_s_h(xcp.', ht.', pdp, p.Nfft, p.Fs, p.Tg).';            % Sinal apos canal
            y = y(:);

            w = sqrt(noise_var_time/2)*(randn(size(y)) + 1i*randn(size(y))); % Ruido na antena r
            y = y + w;

            Y(:,r) = ofdm_rx(y, p);                                          % Sinal recebido em frequencia
        end

        sh = sum(conj(H).*Y, 2) ./ (sum(abs(H).^2, 2) + eps);                % Combinacao MRC
        bh = qamdemod(sh, M, 'OutputType', 'bit', 'UnitAveragePower', true);

        nerr = nerr + sum(bits ~= bh(:));
        ntot = ntot + numel(bits);

        if nerr >= p.min_bit_errors && n >= 200
            break;
        end
    end

    ber(ie) = nerr/ntot;
    fprintf('  1x%d MRC, %d-QAM, %2d dB -> %.4e  (%d simbolos OFDM)\n', ...
        Nrx, M, EbN0(ie), ber(ie), n);

end

end

function ber = sim_sfbc_ofdm(M, EbN0, pdp, p, Nrx, equal_adjacent)
% Simula SFBC Alamouti com duas antenas transmissoras e Nrx antenas recetoras

kmod = log2(M);
ber = zeros(numel(EbN0),1);

for ie = 1:numel(EbN0)

    EbN0lin = 10^(EbN0(ie)/10);
    N0 = 1/(kmod*EbN0lin);
    noise_var_time = N0/p.Nfft;

    nerr = 0;
    ntot = 0;

    for n = 1:p.N_OFDM_SYM

        bits = randi([0 1], p.Nused*kmod, 1);
        s = qammod(bits, M, 'InputType', 'bit', 'UnitAveragePower', true);

        [S1, S2] = sf_coding(s);                                           % Codificacao de Alamouti em frequencia

        x1cp = ofdm_tx(S1/sqrt(2), p);                                     % Antena 1 com normalizacao de potencia
        x2cp = ofdm_tx(S2/sqrt(2), p);                                     % Antena 2 com normalizacao de potencia

        H = zeros(p.Nused, 2, Nrx);                                        % H(subportadora, transmissor, recetor)
        y = zeros(p.Nfft+p.Ncp, Nrx);                                      % Sinais temporais recebidos
        Yideal = zeros(p.Nused, Nrx);                                      % Caso ideal com H(k+1)=H(k)

        for r = 1:Nrx

            [h1t, h1f] = channel_gen(pdp, p.Fs, p.Nfft);                   % Canal Tx1 -> Rxr
            [h2t, h2f] = channel_gen(pdp, p.Fs, p.Nfft);                   % Canal Tx2 -> Rxr

            H1 = get_active_h(h1f, p);
            H2 = get_active_h(h2f, p);

            if equal_adjacent
                H1 = set_equal_pairs(H1);                                  % Forca H1(k+1)=H1(k)
                H2 = set_equal_pairs(H2);                                  % Forca H2(k+1)=H2(k)
            end

            H(:,1,r) = H1(:)/sqrt(2);                                      % Canal efetivo da antena 1
            H(:,2,r) = H2(:)/sqrt(2);                                      % Canal efetivo da antena 2

            if equal_adjacent

                Yideal(:,r) = H(:,1,r).*S1(:) + H(:,2,r).*S2(:);            % Sinal ideal diretamente em frequencia

            else

                y1 = conv_s_h(x1cp.', h1t.', pdp, p.Nfft, p.Fs, p.Tg).';    % Propagacao do sinal da antena 1
                y2 = conv_s_h(x2cp.', h2t.', pdp, p.Nfft, p.Fs, p.Tg).';    % Propagacao do sinal da antena 2
                y(:,r) = y1(:) + y2(:);                                    % Soma dos dois sinais na antena recetora

            end
        end

        if equal_adjacent

            W = sqrt(N0/2)*(randn(size(Yideal)) + 1i*randn(size(Yideal)));  % Ruido em frequencia para o caso ideal
            Y = Yideal + W;

        else

            W = sqrt(noise_var_time/2)*(randn(size(y)) + 1i*randn(size(y))); % Ruido no tempo
            y = y + W;

            Y = zeros(p.Nused, Nrx);
            for r = 1:Nrx
                Y(:,r) = ofdm_rx(y(:,r), p);                               % Conversao para frequencia em cada antena Rx
            end

        end

        sh = sf_decoding(Y, H);                                            % Descodificacao SFBC por minimos quadrados
        bh = qamdemod(sh, M, 'OutputType', 'bit', 'UnitAveragePower', true);

        nerr = nerr + sum(bits ~= bh(:));
        ntot = ntot + numel(bits);

        if nerr >= p.min_bit_errors && n >= 200
            break;
        end
    end

    ber(ie) = nerr/ntot;
    fprintf('  2x%d SFBC, %d-QAM, %2d dB -> %.4e  (%d simbolos OFDM)\n', ...
        Nrx, M, EbN0(ie), ber(ie), n);

end

end

%% OFDM

function xcp = ofdm_tx(S, p)

X = zeros(p.Nfft,1);            % Grelha de frequencia completa
X(p.active_idx) = S(:);         % Colocacao dos dados nas subportadoras ativas

x = ifft(ifftshift(X), p.Nfft); % IFFT com a ordenacao correta para o MATLAB
xcp = [x(end-p.Ncp+1:end); x];  % Adicao do prefixo ciclico

end

function S = ofdm_rx(ycp, p)

y = ycp(p.Ncp+1:p.Ncp+p.Nfft);  % Remocao do prefixo ciclico
Y = fftshift(fft(y, p.Nfft));   % FFT e recentragem da grelha

S = Y(p.active_idx);            % Selecao das subportadoras ativas

end

function H = get_active_h(hf, p)

hf = fftshift(hf(:));           % Alinhamento da resposta em frequencia
H = hf(p.active_idx);           % Selecao dos coeficientes usados

end

%% SFBC

function [X1, X2] = sf_coding(s)

X1 = zeros(size(s));             % Simbolos enviados pela antena 1
X2 = zeros(size(s));             % Simbolos enviados pela antena 2

for k = 1:2:numel(s)

    s1 = s(k);
    s2 = s(k+1);

    X1(k)   = s1;                % Antena 1, subportadora k
    X2(k)   = s2;                % Antena 2, subportadora k
    X1(k+1) = -conj(s2);         % Antena 1, subportadora k+1
    X2(k+1) =  conj(s1);         % Antena 2, subportadora k+1

end

end

function sh = sf_decoding(Y, H)

Nused = size(Y,1);               % Numero de subportadoras ativas
Nrx = size(Y,2);                 % Numero de antenas recetoras

sh = zeros(Nused,1);             % Simbolos estimados

for k = 1:2:Nused

    A = zeros(2*Nrx, 2);          % Matriz do sistema linear
    b = zeros(2*Nrx, 1);          % Vetor de observacoes

    for r = 1:Nrx

        h1k  = H(k,1,r);
        h2k  = H(k,2,r);
        h1k1 = H(k+1,1,r);
        h2k1 = H(k+1,2,r);

        rr = 2*r - 1;

        A(rr,:) = [h1k h2k];                       % Equacao da subportadora k
        b(rr) = Y(k,r);

        A(rr+1,:) = [conj(h2k1) -conj(h1k1)];      % Equacao conjugada da subportadora k+1
        b(rr+1) = conj(Y(k+1,r));

    end

    s_hat = (A'*A + 1e-12*eye(2))\(A'*b);          % Solucao por minimos quadrados

    sh(k)   = s_hat(1);
    sh(k+1) = s_hat(2);

end

end

function H2 = set_equal_pairs(H)

H2 = H(:);                       % Garante vetor coluna

for k = 1:2:numel(H2)
    H2(k+1) = H2(k);             % Forca H(k+1)=H(k)
end

end

%% Figuras

function plot_ber(EbN0, B, leg, titulo, floor_value)

figure('Color','w', 'Name', titulo);
set(gcf, 'Units', 'centimeters', 'Position', [2 2 18 10]);

marcadores = {'-o','-s','-d','-^','-v','-x'};
hold on;

for c = 1:size(B,2)

    yplot = max(B(:,c), floor_value); % escala logaritmica pah ficar percetivel

    semilogy(EbN0, yplot, marcadores{1+mod(c-1,numel(marcadores))}, ...
        'LineWidth', 2.0, 'MarkerSize', 7);

end

grid on;
box on;

set(gca, 'YScale', 'log');

xlabel('$E_b/N_0$ (dB)', 'Interpreter','latex');
ylabel('BER', 'Interpreter','latex');
title(titulo, 'Interpreter','none');

xlim([0 25]);
xticks(0:5:25);

ylim([floor_value 1]);
yticks([1e-6 1e-5 1e-4 1e-3 1e-2 1e-1 1]);

legend(leg, ...
    'Location','southoutside', ...
    'Orientation','horizontal', ...
    'NumColumns', min(4, numel(leg)));

end