function trab2_ofdm_103425

clear all
clc
close all

%% allocating memory & Initialization  %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
N_OFDM_SYM = 1e4;             % numero de simbolos
Nc = 512;                     % subcarriers / FFT size
Fs = 3.84e6;                  
Tu = 66.6e-6;                 
Tg = 5.21e-6;                 
Ts = Tu + Tg;                 % duracao simbolo OFDM
Delta_f = 15e3;               
Ncp = round(Tg*Fs);           % CP

EbN0_awgn = 0:2:10;           % Eb/N0 para ruido
EbN0 = 0:4:32;                % Eb/N0 para multipath case

M_list = [4 16 64 256];       % constelacoes

load channel_pdp.mat          

% Gerar dados
M = 4;
data = randi([0 1], Nc*log2(M)*N_OFDM_SYM, 1); % numero de bits gerados depende da matriz
data = reshape(data, Nc*log2(M), N_OFDM_SYM); % Mudar de vetor para matriz com reshape

ber_ofdm = zeros(1, N_OFDM_SYM);

for k = 1:N_OFDM_SYM  

    %################# Transmitter #################
    % data generation
    x = data(:,k);

    % data modulation
    simb = qammod(x, M, 'InputType', 'bit', 'UnitAveragePower', true);

    % OFDM FRAMING + CP
    s = ifft(simb, Nc);
    s_cp = [s(end-Ncp+1:end); s];

    %################# Channel Model #################
    % direct connection
    r = s_cp;

    %################# Receiver #################
    % CP removal + FFT
    r_no_cp = r(Ncp+1:Ncp+Nc);
    y = fft(r_no_cp, Nc);

    % data demodulation
    x_hat = qamdemod(y, M, 'OutputType', 'bit', 'UnitAveragePower', true);

    % BER computation
    ber_ofdm(k) = compute_ber(x, x_hat);

end

ber_direct = mean(ber_ofdm);
fprintf('Average BER = %.3e\n\n', ber_direct); % sem ruido deve ser nulo

%%%%%% OFDM com ruido %%%%% repetir maior parte do de cima

ber_awgn = zeros(length(EbN0_awgn), length(M_list));

for m_idx = 1:length(M_list)

    M = M_list(m_idx);
    fprintf('\nModulation %d-QAM\n', M);

    for p = 1:length(EbN0_awgn)

        data = randi([0 1], Nc*log2(M)*N_OFDM_SYM, 1);
        data = reshape(data, Nc*log2(M), N_OFDM_SYM);

        ber_ofdm = zeros(1, N_OFDM_SYM);

        for k = 1:N_OFDM_SYM  

            %################# Transmitter #################
            % data generation
            x = data(:,k);

            % data modulation
            simb = qammod(x, M, 'InputType', 'bit', 'UnitAveragePower', true);

            % OFDM FRAMING + CP
            s = ifft(simb, Nc);
            s_cp = [s(end-Ncp+1:end); s];

            %################# Channel Model #################
            % awgn noise
            Pr = mean(abs(s_cp).^2);
            n = noise_gen(Pr, EbN0_awgn(p), M, length(s_cp));
            r = s_cp + n;

            %################# Receiver #################
            % CP removal + FFT
            r_no_cp = r(Ncp+1:Ncp+Nc);
            y = fft(r_no_cp, Nc);

            % data demodulation
            x_hat = qamdemod(y, M, 'OutputType', 'bit', 'UnitAveragePower', true);

            % BER computation
            ber_ofdm(k) = compute_ber(x, x_hat);

        end

        ber_each_eb(p) = mean(ber_ofdm);
        ber_awgn(p, m_idx) = ber_each_eb(p);

        fprintf('Eb/N0 = %2d dB -> BER = %.4e\n', EbN0_awgn(p), ber_each_eb(p));

    end
end

fprintf('\n');

%%%%% OFDM com multipath + equalization %%%%

ber_time = zeros(length(EbN0), length(M_list));

for m_idx = 1:length(M_list)

    M = M_list(m_idx);
    fprintf('\nModulation %d-QAM\n', M);

    for p = 1:length(EbN0)    

        data = randi([0 1], Nc*log2(M)*N_OFDM_SYM, 1);
        data = reshape(data, Nc*log2(M), N_OFDM_SYM);

        ber_ofdm = zeros(1, N_OFDM_SYM);

        for k = 1:N_OFDM_SYM 

            %################# Transmitter #################
            % data generation
            x = data(:,k);

            % data modulation
            simb = qammod(x, M, 'InputType', 'bit', 'UnitAveragePower', true);

            % OFDM FRAMING + CP
            s = ifft(simb, Nc);
            s_cp = [s(end-Ncp+1:end); s];

            %################# Channel Model #################
            % multipath channel
            [ht, Hf] = channel_gen(pdp, Fs, Nc);
            r_channel = conv_s_h(s_cp.', ht.', pdp, Nc, Fs, Tg).';

            % awgn noise
            Pr = mean(abs(r_channel).^2);
            n = noise_gen(Pr, EbN0(p), M, length(r_channel));
            r = r_channel + n;

            %################# Receiver #################
            % CP removal + FFT
            r_no_cp = r(Ncp+1:Ncp+Nc);
            y = fft(r_no_cp, Nc);

            % Equalization
            g = conj(Hf) ./ (abs(Hf).^2 + 1e-12);
            y_eq = y .* g;

            % data demodulation
            x_hat = qamdemod(y_eq, M, 'OutputType', 'bit', 'UnitAveragePower', true);

            % BER computation
            ber_ofdm(k) = compute_ber(x, x_hat);

        end

        ber_each_eb(p) = mean(ber_ofdm);
        ber_time(p, m_idx) = ber_each_eb(p);

        fprintf('Eb/N0 = %2d dB -> BER = %.4e\n', EbN0(p), ber_each_eb(p));

    end
end

fprintf('\n');

%% circuito equivalente OFDM no dominio da freq

ber_freq = zeros(length(EbN0), length(M_list));

for m_idx = 1:length(M_list)

    M = M_list(m_idx);
    fprintf('\nModulation %d-QAM\n', M);

    for p = 1:length(EbN0)

        data = randi([0 1], Nc*log2(M)*N_OFDM_SYM, 1);
        data = reshape(data, Nc*log2(M), N_OFDM_SYM);

        ber_ofdm = zeros(1, N_OFDM_SYM);

        for k = 1:N_OFDM_SYM

            %################# Transmitter #################
            % data generation
            x = data(:,k);

            % data modulation
            simb = qammod(x, M, 'InputType', 'bit', 'UnitAveragePower', true);

            %################# Channel Model #################
            % channel in frequency
            [ht, Hf] = channel_gen(pdp, Fs, Nc); % warning a pedir para usar [~, Hf], mas optei para manter a mesma estrutura ao longo do código 
            y_channel = simb .* Hf;

            % awgn noise
            Pr = mean(abs(y_channel).^2);
            n = noise_gen(Pr, EbN0(p), M, length(y_channel));
            y = y_channel + n;

            %################# Receiver #################
            % Equalization
            g = conj(Hf) ./ (abs(Hf).^2 + 1e-12);
            y_eq = y .* g;

            % data demodulation
            x_hat = qamdemod(y_eq, M, 'OutputType', 'bit', 'UnitAveragePower', true);

            % BER computation
            ber_ofdm(k) = compute_ber(x, x_hat);

        end

        ber_each_eb(p) = mean(ber_ofdm);
        ber_freq(p, m_idx) = ber_each_eb(p);

        fprintf('Eb/N0 = %2d dB -> BER = %.4e\n', EbN0(p), ber_each_eb(p));

    end
end

fprintf('\nFim\n');

%  Ploting %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% Graficos

figure
semilogy(EbN0_awgn, ber_awgn(:,1), '-o')
hold on
semilogy(EbN0_awgn, ber_awgn(:,2), '-o')
semilogy(EbN0_awgn, ber_awgn(:,3), '-o')
semilogy(EbN0_awgn, ber_awgn(:,4), '-o')
grid on
xlabel('Eb/N0 (dB)')
ylabel('BER')
title('OFDM com AWGN')
legend('4-QAM','16-QAM','64-QAM','256-QAM')

for m_idx = 1:length(M_list)
    figure
    semilogy(EbN0, ber_time(:,m_idx), '-o')
    hold on
    semilogy(EbN0, ber_freq(:,m_idx), '-s')
    grid on
    xlabel('Eb/N0 (dB)')
    ylabel('BER')
    title(sprintf('%d-QAM', M_list(m_idx)))
    legend('Tempo','Frequencia')
end

figure
semilogy(EbN0_awgn, ber_awgn(:,1), '-o')
hold on
semilogy(EbN0, ber_time(:,1), '-s')
semilogy(EbN0, ber_freq(:,1), '-d')
grid on
xlabel('Eb/N0 (dB)')
ylabel('BER')
title('Comparacao para 4-QAM')
legend('AWGN','Tempo','Frequencia')


end

%%%%%%%%%%%%%%% Auxiliary Functions %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%***************** Channel Generation *****************
function [ht, Hf] = channel_gen(pdp, samp_freq, Nc)

delays_ns = pdp(:,1);
powers_dB = pdp(:,2);

powers_lin = 10.^(powers_dB/10);
powers_lin = powers_lin / sum(powers_lin);

N_paths = length(delays_ns);

% cada path
ht = sqrt(powers_lin/2) .* (randn(N_paths,1) + 1j*randn(N_paths,1));

% Hf
Tsamp = 1/samp_freq;
delay_samples = round((delays_ns*1e-9)/Tsamp);

h_disc = zeros(max(delay_samples)+1,1);

for i = 1:N_paths
    h_disc(delay_samples(i)+1) = h_disc(delay_samples(i)+1) + ht(i);
end

Hf = fft(h_disc, Nc);

end

%***************** Noise Generation *****************
function n = noise_gen(Pr, EbN0dB, M, N)

sigma2 = Pr * 10^(-EbN0dB/10) / (2*log2(M));
n = sqrt(sigma2) * (randn(N,1) + 1j*randn(N,1));

end

%***************** BIT error rate ********************
function [ber] = compute_ber(x, y)

ber = sum(x ~= y) / length(x);

end