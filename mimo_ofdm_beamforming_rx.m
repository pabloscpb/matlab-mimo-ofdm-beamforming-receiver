clc;
clear all;

% Cargar señales recibidas
load('signals_input.mat'); % contiene xmimo

% Parámetros del sistema
M = 10; K = 3; Nfft = 256; L = 4; Tcoh = 10; Tpil = 4; Tdat = 6;
Ep = 10; rho_dB = 8; rho = 10^(rho_dB/10); N = Nfft + L;
fs=8000;

% Pilotos ortogonales
pilots = sqrt(Ep) * fft(eye(Tpil));
pilots = pilots(1:K,:); % 3 usuarios

% Inicializar matriz de símbolos decodificados
W4rec = [];

% Procesar cada bloque de coherencia
for ncoh = 0:30
    xcoh = xmimo(:, ncoh*Tcoh*N + 1 : (ncoh+1)*Tcoh*N);
    Xcoh = demod_ofdm_block(xcoh, Nfft, L);

    Xpil = Xcoh(:, 1:Nfft*Tpil);
    Xdat = Xcoh(:, Nfft*Tpil+1:end);

    % === Parámetros necesarios ===
    Es     = 10;             % Energía media por símbolo
    rho_u  = 8;              % SNR en dB (como indica el guion)
    sigma2 = Es / (10^(rho_u/10));  % Potencia del ruido
    powM   = 1;                         % Potencia media por canal (RH = powM·M·I_K)
    
    % === Pilotos transmitidos por los K usuarios ===
    pilots = sqrt(Es) * fft(eye(Tpil));  % DFT orthogonal pilot book
    pilots = pilots(1:K,:);              % K x Tpil
    
    % === Definir matriz de correlación espacial del canal ===
    Rh = powM * M * eye(K);             % R_H = powM · M · I_K

    % === Inicializar matrices de estimación ===
    Hest_LS   = zeros(M, K, Nfft);  % Estimación por LS
    Hest_MMSE = zeros(M, K, Nfft);  % Estimación por MMSE (asumiendo Rh = I)
    
    % === Estimar canal para cada subportadora ===
    for l = 1:Nfft
        % Extraer las muestras piloto en la subportadora l
        % (una columna cada Nfft → 4 columnas por símbolo piloto)
        Xpil_l = reshape(Xpil(:, l:Nfft:end), M, Tpil);  % M x Tpil
    
        % === Estimación LS explícita (como en clase) ===
        % H = X · S^H · (S S^H)^(-1)
        Hest_LS(:,:,l) = Xpil_l * pilots' / (pilots*pilots');  

        % === Estimación MMSE (exactamente como en fórmula del profesor) ===
        %  H = X * inv(S * Rh * S' + sigma2 * M * I) * Rh * S'
        A = pilots' * Rh * pilots + sigma2 * M * eye(Tpil);  
        B = Rh * pilots;                                     
        Hest_MMSE(:,:,l) = Xpil_l * (A \ B');                
    end

    % Inicializar matrices para guardar resultados
    S_hat_MF     = zeros(K, size(Xdat, 2));
    S_hat_ZF     = zeros(K, size(Xdat, 2));
    S_hat_MMSE_b = zeros(K, size(Xdat, 2));
    S_hat_MMSE_u = zeros(K, size(Xdat, 2));
    
    % Constante para MMSE
    alpha = rho;
    
    % Para cada subportadora
    for l = 1:Nfft
        H = Hest_LS(:,:,l);        % M x K
        X = reshape(Xdat(:, l:Nfft:end), M, Tdat);  % M x Tdat
    
        % === Maximum Ratio Combined (MRC) ===
        %   x_hat = H^H * y
        W_MF = H';                   % K x M
        S_hat_MF(:, l:Nfft:end) = W_MF * X;
    
        % === Zero Forcing (ZF) ===
        %   x_hat = ((H' * H)^(-1) * H') * y
        W_ZF = (H' * H) \ H';   % (K x K) \ (K x M) = K x M
        S_hat_ZF(:, l:Nfft:end) = W_ZF * X;
    
        % === MMSE biased ===
        %   x_hat = (W = H * (H' * H + sigma2 * I)^(-1))' * y
        W_MMSE_b = H * ((H' * H + sigma2 * eye(K)) \ eye(K));  % M x K
        S_hat_MMSE_b(:, l:Nfft:end) = W_MMSE_b' * X;    % K x Tdat
    
        % === MMSE unbiased ===
        %   W_MMSE_b = H * (H' * H + sigma2 * I)^(-1)
        %   D = diag(1 ./ diag((H' * H + sigma2 * I)^(-1) * H' * H))
        %   W_MMSE_u = W_MMSE_b * D
        temp = (H' * H + sigma2 * eye(K)) \ (H' * H);          % K x K
        D = diag(1 ./ diag(temp));                             % K x K
        W_MMSE_u = W_MMSE_b * D;                               % M x K
        S_hat_MMSE_u(:, l:Nfft:end) = W_MMSE_u' * X;     % K x Tdat
    end

    symbols = qamdemod(S_hat_MMSE_b, 16, 'UnitAveragePower', true);
    W4rec = [W4rec, symbols];

    % Asumimos QAM-16 normalizado
    mod_order = 16;
    S_all = {S_hat_MF, S_hat_ZF, S_hat_MMSE_b, S_hat_MMSE_u};
    beamformer_names = {'MF', 'ZF', 'MMSE_biased', 'MMSE_unbiased'};
    
    % Simulamos los datos transmitidos aleatoriamente
    data_tx = randi([0 mod_order-1], K, size(S_hat_MF, 2));
    symbols_tx = qammod(data_tx, mod_order, 'UnitAveragePower', true);
    
    % Inicializar acumuladores de errores
    if ncoh == 0
        total_errors = zeros(length(S_all), K);
        total_bits = zeros(1, K);
        total_symbols = zeros(1, K);
        total_sym_errors = zeros(length(S_all), K);
        total_snr = zeros(length(S_all), K);
    end
    
    % Comparar cada beamformer
    for b = 1:length(S_all)
        S_rx = S_all{b};
    
        % Demodular a bits
        data_rx = qamdemod(S_rx, mod_order, 'UnitAveragePower', true);
        
        % Calcular BER y SER por usuario
        for k = 1:K
            bits_tx = de2bi(data_tx(k,:), log2(mod_order), 'left-msb');
            bits_rx = de2bi(data_rx(k,:), log2(mod_order), 'left-msb');
    
            % BER
            err = sum(bits_tx(:) ~= bits_rx(:));
            total_errors(b, k) = total_errors(b, k) + err;
            total_bits(k) = total_bits(k) + numel(bits_tx);

            % SER
            sym_err = sum(data_tx(k,:) ~= data_rx(k,:));
            total_sym_errors(b, k) = total_sym_errors(b, k) + sym_err;
            total_symbols(k) = total_symbols(k) + length(data_tx(k,:));
    
            % SNR estimado por usuario (potencia señal vs error)
            e = S_rx(k,:) - symbols_tx(k,:);
            signal_power = mean(abs(symbols_tx(k,:)).^2);
            noise_power = mean(abs(e).^2);
            total_snr(b, k) = total_snr(b, k) + 10*log10(signal_power / noise_power);
        end
    end
end

fprintf('\n=== Resultados BER, SER y SNR por Beamformer ===\n');
for b = 1:length(S_all)
    fprintf('\n[%s]\n', beamformer_names{b});
    for k = 1:K
        ber = total_errors(b, k) / total_bits(k);
        ser = total_sym_errors(b, k) / total_symbols(k);
        avg_snr = total_snr(b, k) / (ncoh + 1);  % promedio SNR
        fprintf('Usuario %d: BER = %.5f | SER = %.5f | SNR = %.2f dB\n', k, ber, ser, avg_snr);
    end
end

% Reconstrucción y reproducción de audio por usuario
for k = 1:K
    qam_data = W4rec(k, :);
    audio = qam16_to_audio8bit(qam_data);
    audiowrite(sprintf('usuario_%d.wav', k), audio, fs);
    sound(audio/128, fs); % Reproduce el audio normalizado
    pause(length(audio)/fs + 1); % Espera a que termine antes de reproducir el siguiente
end

% === Guardar matriz de símbolos recibidos ===
save('simbolos_output.mat', 'W4rec');
