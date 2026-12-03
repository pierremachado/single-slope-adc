% =========================================================================
% ANALISE_ADC_RAMPA.M
% Analise estatica e dinamica do ADC de Rampa Simples (8 bits, 0 a 5 V)
% simulado no LTspice (senoidal e triangular em 500 Hz e 1 Hz).
%
% Metricas calculadas (alinhadas ao padrao TEC513 / pbl2-pds):
%   - Erro de Offset (LSB, mV, %FSR)
%   - Erro de Ganho (ganho medido, LSB, mV, %FSR)
%   - Erro de Fundo de Escala / Full-Scale Error (LSB, mV, %FSR) + Overflow
%   - DNL e INL (Histograma uniforme no tempo / IEEE 1241 + Transicoes diretas)
%   - Missing Codes e Monotonicidade (faixa util vs faixa total com wrap-around)
%   - RMSE, MAE, Erro Maximo e Tempo de Conversao variavel
% =========================================================================

clear; clc; close all;

% Configurar backend grafico headless confiavel no Windows
try
    graphics_toolkit("qt");
catch
    try
        graphics_toolkit("gnuplot");
    catch
    end
end

script_dir = fileparts(mfilename('fullpath'));
base_dir = fileparts(script_dir);
exp_dir  = fullfile(base_dir, 'exports');
res_dir  = fullfile(base_dir, 'results');
if ~exist(res_dir, 'dir'), mkdir(res_dir); end

VREF   = 5.0;
NBITS  = 8;
LEVELS = 2^NBITS;            % 256 niveis (0..255)
LSB_V  = VREF / LEVELS;      % 5 / 256 = 0.01953125 V = 19.53125 mV
LSB_MV = LSB_V * 1e3;

cases = {
    struct('id', 'seno_500hz', 'label', 'Senoidal 500 Hz',   'wave', 'sine',       'freq', 500, 'period', 1/500, 't_start', 0.002, 'n_cyc', 9);
    struct('id', 'tri_500hz',  'label', 'Triangular 500 Hz', 'wave', 'triangular', 'freq', 500, 'period', 1/500, 't_start', 0.002, 'n_cyc', 9);
    struct('id', 'seno_1hz',   'label', 'Senoidal 1 Hz',     'wave', 'sine',       'freq', 1,   'period', 1.0,   't_start', 0.010, 'n_cyc', 1);
    struct('id', 'tri_1hz',    'label', 'Triangular 1 Hz',   'wave', 'triangular', 'freq', 1,   'period', 1.0,   't_start', 0.010, 'n_cyc', 1);
};

results = cell(numel(cases), 1);

for idx = 1:numel(cases)
    c = cases{idx};
    conv_file = fullfile(exp_dir, [c.id, '_conversoes.csv']);
    wave_file = fullfile(exp_dir, [c.id, '_waveform.csv']);

    fprintf('\n====================================================================\n');
    fprintf('ANALISANDO: %s\n', c.label);
    fprintf('====================================================================\n');

    % Carregar CSVs (pula 1 linha de cabecalho)
    C_data = dlmread(conv_file, ',', 1, 0);
    W_data = dlmread(wave_file, ',', 1, 0);

    t_c    = C_data(:, 1);
    vin_c  = C_data(:, 2);
    vramp_c= C_data(:, 3);
    vdac_c = C_data(:, 4);
    code_c = C_data(:, 5);
    dt_us  = C_data(:, 6);

    t_w    = W_data(:, 1);
    vin_w  = W_data(:, 2);
    vramp_w= W_data(:, 3);
    vdac_w = W_data(:, 4);
    code_w = W_data(:, 5);

    % Janela em regime permanente (numero inteiro de ciclos)
    t0 = c.t_start;
    t1 = t0 + c.n_cyc * c.period;

    mask_c = (t_c >= t0) & (t_c <= t1);
    t_cs    = t_c(mask_c);
    vin_cs  = vin_c(mask_c);
    vdac_cs = vdac_c(mask_c);
    code_cs = code_c(mask_c);
    dt_uss  = dt_us(mask_c);

    mask_w = (t_w >= t0) & (t_w < t1);
    t_ws    = t_w(mask_w);
    vin_ws  = vin_w(mask_w);
    vramp_ws= vramp_w(mask_w);
    vdac_ws = vdac_w(mask_w);
    code_ws = code_w(mask_w);

    % Codigo ideal continuo (em unidades de LSB = VREF/256): x_ideal = Vin / LSB_V
    % Observacao: o contador de 8 bits representa 0..255; Vin = 5.0V corresponde a 256 -> wrap-around para 0!
    x_ideal_c = vin_cs / LSB_V;
    x_ideal_clip = min(255.0, max(0.0, x_ideal_c));

    % Detectar eventos de overflow/wrap-around (Vin > 4.90 V mas codigo caiu para <= 5)
    wrap_mask = (vin_cs > 4.90) & (code_cs <= 5);
    n_wraps = sum(wrap_mask);

    % ---------------------------------------------------------------------
    % 1. GANHO, OFFSET E FUNDO DE ESCALA (regressao linear na faixa central)
    %    Alinhado com computeStaticAndTimeErrors.m (pbl2-pds)
    % ---------------------------------------------------------------------
    lin_mask = (~wrap_mask) & (x_ideal_c >= 10) & (x_ideal_c <= 245) & (code_cs > 0) & (code_cs < 255);
    x_lin = x_ideal_c(lin_mask);
    y_lin = code_cs(lin_mask);

    x_mean = mean(x_lin);
    y_mean = mean(y_lin);
    measured_gain = sum((x_lin - x_mean) .* (y_lin - y_mean)) / max(1e-12, sum((x_lin - x_mean).^2));
    intercept_lsb = y_mean - measured_gain * x_mean;

    % Offset no zero (intercepto b) e offset no ponto medio (como no pbl2-pds)
    offset_zero_lsb = intercept_lsb;
    offset_mid_lsb  = (measured_gain * 127.5 + intercept_lsb) - 127.5;
    gain_error_lsb  = (measured_gain - 1.0) * 255.0;

    % Erro de Fundo de Escala (Full-Scale Error): desvio no codigo 255 (y_fit(255) - 255)
    % Equivalente a offset_zero + gain_error
    fs_error_lsb = (measured_gain * 255.0 + intercept_lsb) - 255.0;

    % Conversoes para mV e %FSR (FSR = 256 LSB = 5.0 V)
    offset_zero_mv  = offset_zero_lsb * LSB_MV;
    offset_zero_pct = (offset_zero_lsb / LEVELS) * 100.0;
    offset_mid_mv   = offset_mid_lsb * LSB_MV;
    offset_mid_pct  = (offset_mid_lsb / LEVELS) * 100.0;
    gain_error_mv   = gain_error_lsb * LSB_MV;
    gain_error_pct  = (gain_error_lsb / LEVELS) * 100.0;
    fs_error_mv     = fs_error_lsb * LSB_MV;
    fs_error_pct    = (fs_error_lsb / LEVELS) * 100.0;

    % ---------------------------------------------------------------------
    % 2. ERROS NO TEMPO (nas conversoes e na forma de onda uniforme)
    % ---------------------------------------------------------------------
    err_conv_lsb = code_cs - x_ideal_clip;
    err_conv_nowr = code_cs(~wrap_mask) - x_ideal_clip(~wrap_mask);

    rmse_conv_lsb = sqrt(mean(err_conv_lsb.^2));
    rmse_nowr_lsb = sqrt(mean(err_conv_nowr.^2));
    mae_conv_lsb  = mean(abs(err_conv_lsb));
    max_err_nowr  = max(abs(err_conv_nowr));

    % Erro na forma de onda continua (inclui atraso de retencao ZOH da rampa!)
    err_wave_v   = vdac_ws - vin_ws;
    rmse_wave_mv = sqrt(mean(err_wave_v.^2)) * 1e3;
    rmse_wave_lsb= rmse_wave_mv / LSB_MV;

    % ---------------------------------------------------------------------
    % 3. LINEARIDADE (DNL, INL, MISSING CODES, MONOTONICIDADE)
    %    Metodo A: Histograma uniforme no tempo sobre 1..N ciclos exatos
    %              (corrige automaticamente a taxa de conversao variavel!)
    %              - Triangular: PDF uniforme
    %              - Senoidal: IEEE Std 1241 (-cos(pi*C(k)/N))
    % ---------------------------------------------------------------------
    % Para evitar que o wrap-around (Vin > 4.98V -> code 0) contamine o codigo 0 no histograma,
    % calculamos tambem filtrando amostras com wrap-around (para avaliacao na faixa util 0..255)
    wrap_w = (vin_ws > 4.90) & (code_ws <= 5);
    code_ws_clean = code_ws;
    code_ws_clean(wrap_w) = 255; % satura apenas no calculo de histograma sem wrap

    code_counts_raw   = histc(code_ws, 0:255); code_counts_raw = code_counts_raw(:);
    code_counts_clean = histc(code_ws_clean, 0:255); code_counts_clean = code_counts_clean(:);

    k_min = 0;
    k_max = 255;
    inner_idx = (k_min + 2):(k_max); % codigos 1..254 (indices 2..255 em Octave 1-based)

    dnl_hist = nan(256, 1);
    inl_hist = nan(256, 1);

    if strcmp(c.wave, 'sine')
        n_tot = sum(code_counts_clean);
        cum_c = cumsum(code_counts_clean);
        t_lo = -cos(pi * (cum_c(inner_idx - 1) / n_tot));
        t_hi = -cos(pi * (cum_c(inner_idx) / n_tot));
        w_codes = t_hi - t_lo;
        w_avg = mean(w_codes);
        dnl_hist(inner_idx) = (w_codes / w_avg) - 1.0;
        inl_hist(inner_idx) = cumsum(dnl_hist(inner_idx));
    else
        expected_hits = mean(code_counts_clean(inner_idx));
        dnl_hist(inner_idx) = (code_counts_clean(inner_idx) / expected_hits) - 1.0;
        inl_hist(inner_idx) = cumsum(dnl_hist(inner_idx));
    end

    missing_codes_hist = sum(code_counts_clean(inner_idx) == 0);
    dnl_hist_min = min(dnl_hist(inner_idx));
    dnl_hist_max = max(dnl_hist(inner_idx));
    dnl_hist_rms = sqrt(mean(dnl_hist(inner_idx).^2));
    inl_hist_min = min(inl_hist(inner_idx));
    inl_hist_max = max(inl_hist(inner_idx));
    inl_hist_rms = sqrt(mean(inl_hist(inner_idx).^2));

    % ---------------------------------------------------------------------
    %    Metodo B: Curva de transferencia direta (Vin medio por codigo)
    %              e transicoes T_k entre codigos adjacentes (exato p/ 1 Hz)
    % ---------------------------------------------------------------------
    % Curva de transferencia empirica: media do codigo por nivel ideal quantizado 0..255
    ideal_q_c = min(255, max(0, floor(x_ideal_c)));
    mean_code_all   = nan(256, 1);
    mean_code_clean = nan(256, 1);
    vin_center_by_code = nan(256, 1);

    for k = 0:255
        mk = (ideal_q_c == k);
        if any(mk)
            mean_code_all(k + 1) = mean(code_cs(mk));
        end
        mk_cl = mk & (~wrap_mask);
        if any(mk_cl)
            mean_code_clean(k + 1) = mean(code_cs(mk_cl));
        end

        mc_k = (code_cs == k) & (~wrap_mask);
        if any(mc_k)
            vin_center_by_code(k + 1) = mean(vin_cs(mc_k));
        end
    end

    % Transicoes diretas T_k (k = 1..255) = ponto medio entre centros de codigos adjacentes
    % (robusto ao jitter de fase assincrono do clock de 544.68 kHz)
    T_trans = nan(255, 1);
    for k = 1:255
        if ~isnan(vin_center_by_code(k)) && ~isnan(vin_center_by_code(k + 1))
            T_trans(k) = 0.5 * (vin_center_by_code(k) + vin_center_by_code(k + 1));
        end
    end

    % DNL e INL diretos pelas larguras W_k = T_{k+1} - T_k (codigos 1..254)
    dnl_dir = nan(256, 1);
    inl_dir = nan(256, 1);
    valid_W = ~isnan(T_trans(1:254)) & ~isnan(T_trans(2:255));
    if sum(valid_W) >= 200
        W_v = T_trans(2:255) - T_trans(1:254);
        W_avg = mean(W_v(valid_W));
        dnl_dir(2:255) = (W_v / W_avg) - 1.0;
        inl_dir_vals = zeros(254, 1);
        acc = 0;
        for j = 1:254
            if ~isnan(dnl_dir(j + 1))
                acc = acc + dnl_dir(j + 1);
                inl_dir_vals(j) = acc;
            else
                inl_dir_vals(j) = NaN;
            end
        end
        inl_dir(2:255) = inl_dir_vals;
        dnl_dir_valid = dnl_dir(2:255); dnl_dir_valid = dnl_dir_valid(~isnan(dnl_dir_valid));
        inl_dir_valid = inl_dir(2:255); inl_dir_valid = inl_dir_valid(~isnan(inl_dir_valid));
        dnl_dir_min = min(dnl_dir_valid);
        dnl_dir_max = max(dnl_dir_valid);
        dnl_dir_rms = sqrt(mean(dnl_dir_valid.^2));
        inl_dir_min = min(inl_dir_valid);
        inl_dir_max = max(inl_dir_valid);
        inl_dir_rms = sqrt(mean(inl_dir_valid.^2));
        has_dir = true;
    else
        dnl_dir_min = NaN; dnl_dir_max = NaN; dnl_dir_rms = NaN;
        inl_dir_min = NaN; inl_dir_max = NaN; inl_dir_rms = NaN;
        has_dir = false;
    end

    % Monotonicidade na faixa util (sem wrap-around) e na faixa completa (incluindo 5.0V)
    vc_clean = find(~isnan(mean_code_clean));
    inv_clean = find(diff(mean_code_clean(vc_clean)) < 0);
    nonmono_clean = vc_clean(inv_clean + 1) - 1;
    is_mono_clean = isempty(nonmono_clean);

    vc_all = find(~isnan(mean_code_all));
    inv_all = find(diff(mean_code_all(vc_all)) < 0);
    nonmono_all = vc_all(inv_all + 1) - 1;
    is_mono_all = isempty(nonmono_all);

    % Guardar resultados
    r = struct();
    r.id = c.id; r.label = c.label; r.wave = c.wave; r.freq = c.freq;
    r.n_conv = numel(t_cs);
    r.dt_min_us = min(dt_uss); r.dt_mean_us = mean(dt_uss); r.dt_max_us = max(dt_uss);
    r.fs_eff_hz = 1e6 / r.dt_mean_us;
    r.n_wraps = n_wraps;
    r.measured_gain = measured_gain;
    r.intercept_lsb = intercept_lsb;
    r.offset_zero_lsb = offset_zero_lsb; r.offset_zero_mv = offset_zero_mv; r.offset_zero_pct = offset_zero_pct;
    r.offset_mid_lsb  = offset_mid_lsb;  r.offset_mid_mv  = offset_mid_mv;  r.offset_mid_pct  = offset_mid_pct;
    r.gain_error_lsb  = gain_error_lsb;  r.gain_error_mv  = gain_error_mv;  r.gain_error_pct  = gain_error_pct;
    r.fs_error_lsb    = fs_error_lsb;    r.fs_error_mv    = fs_error_mv;    r.fs_error_pct    = fs_error_pct;
    r.rmse_conv_lsb   = rmse_conv_lsb;   r.rmse_nowr_lsb  = rmse_nowr_lsb;
    r.mae_conv_lsb    = mae_conv_lsb;    r.max_err_nowr   = max_err_nowr;
    r.rmse_wave_mv    = rmse_wave_mv;    r.rmse_wave_lsb  = rmse_wave_lsb;
    r.missing_codes_hist = missing_codes_hist;
    r.dnl_hist = dnl_hist; r.inl_hist = inl_hist;
    r.dnl_hist_min = dnl_hist_min; r.dnl_hist_max = dnl_hist_max; r.dnl_hist_rms = dnl_hist_rms;
    r.inl_hist_min = inl_hist_min; r.inl_hist_max = inl_hist_max; r.inl_hist_rms = inl_hist_rms;
    r.has_dir = has_dir; r.dnl_dir = dnl_dir; r.inl_dir = inl_dir;
    r.dnl_dir_min = dnl_dir_min; r.dnl_dir_max = dnl_dir_max; r.dnl_dir_rms = dnl_dir_rms;
    r.inl_dir_min = inl_dir_min; r.inl_dir_max = inl_dir_max; r.inl_dir_rms = inl_dir_rms;
    r.is_mono_clean = is_mono_clean; r.nonmono_clean = nonmono_clean;
    r.is_mono_all   = is_mono_all;   r.nonmono_all   = nonmono_all;
    r.mean_code_all = mean_code_all; r.mean_code_clean = mean_code_clean;
    r.t_ws = t_ws; r.vin_ws = vin_ws; r.vramp_ws = vramp_ws; r.vdac_ws = vdac_ws; r.code_ws = code_ws;
    r.t_cs = t_cs; r.vin_cs = vin_cs; r.vdac_cs = vdac_cs; r.code_cs = code_cs;
    r.code_counts_clean = code_counts_clean;
    results{idx} = r;

    % Imprimir resumo no console
    fprintf('  Conversoes na janela : %d (Tconv: min=%.1f us, med=%.1f us, max=%.1f us | fs_med=%.1f Hz)\n', ...
            r.n_conv, r.dt_min_us, r.dt_mean_us, r.dt_max_us, r.fs_eff_hz);
    fprintf('  Ganho medido         : %.6f (Erro Ganho: %+.3f LSB | %+.2f mV | %+.3f %%FSR)\n', ...
            r.measured_gain, r.gain_error_lsb, r.gain_error_mv, r.gain_error_pct);
    fprintf('  Erro Offset (zero)   : %+.3f LSB | %+.2f mV | %+.3f %%FSR\n', ...
            r.offset_zero_lsb, r.offset_zero_mv, r.offset_zero_pct);
    fprintf('  Erro Offset (medio)  : %+.3f LSB | %+.2f mV | %+.3f %%FSR\n', ...
            r.offset_mid_lsb, r.offset_mid_mv, r.offset_mid_pct);
    fprintf('  Erro Fundo de Escala : %+.3f LSB | %+.2f mV | %+.3f %%FSR  (Overflows 255->0: %d)\n', ...
            r.fs_error_lsb, r.fs_error_mv, r.fs_error_pct, r.n_wraps);
    fprintf('  DNL (Histograma)     : min=%+.3f, max=%+.3f, rms=%.3f LSB | Missing codes: %d\n', ...
            r.dnl_hist_min, r.dnl_hist_max, r.dnl_hist_rms, r.missing_codes_hist);
    fprintf('  INL (Histograma)     : min=%+.3f, max=%+.3f, rms=%.3f LSB\n', ...
            r.inl_hist_min, r.inl_hist_max, r.inl_hist_rms);
    if r.has_dir
        fprintf('  DNL (Trans. Diretas) : min=%+.3f, max=%+.3f, rms=%.3f LSB\n', ...
                r.dnl_dir_min, r.dnl_dir_max, r.dnl_dir_rms);
        fprintf('  INL (Trans. Diretas) : min=%+.3f, max=%+.3f, rms=%.3f LSB\n', ...
                r.inl_dir_min, r.inl_dir_max, r.inl_dir_rms);
    end
    fprintf('  Monotonicidade       : Faixa util (sem wrap)=%d (inv=%d) | Completa (0..5V)=%d (inv=%d)\n', ...
            r.is_mono_clean, numel(r.nonmono_clean), r.is_mono_all, numel(r.nonmono_all));
    fprintf('  RMSE (conversoes)    : %.3f LSB (sem wrap: %.3f LSB) | RMSE onda continua: %.2f mV (%.2f LSB)\n', ...
            r.rmse_conv_lsb, r.rmse_nowr_lsb, r.rmse_wave_mv, r.rmse_wave_lsb);
end

% =========================================================================
% EXPORTAR TABELA RESUMO CSV
% =========================================================================
csv_out = fullfile(res_dir, 'resumo_metricas.csv');
fid = fopen(csv_out, 'w');
fprintf(fid, 'caso,freq_hz,n_conversoes,tconv_med_us,fs_eff_hz,ganho_medido,erro_ganho_lsb,erro_ganho_mv,erro_ganho_pct,offset_zero_lsb,offset_zero_mv,offset_mid_lsb,offset_mid_mv,erro_fs_lsb,erro_fs_mv,erro_fs_pct,overflows_wrap,dnl_hist_min,dnl_hist_max,dnl_hist_rms,inl_hist_min,inl_hist_max,inl_hist_rms,dnl_dir_min,dnl_dir_max,inl_dir_min,inl_dir_max,missing_codes,monotonico_faixa_util,monotonico_total,rmse_conv_nowr_lsb,rmse_onda_mv\n');
for idx = 1:numel(results)
    r = results{idx};
    fprintf(fid, '%s,%d,%d,%.3f,%.2f,%.6f,%.4f,%.3f,%.4f,%.4f,%.3f,%.4f,%.3f,%.4f,%.3f,%.4f,%d,%.4f,%.4f,%.4f,%.4f,%.4f,%.4f,%.4f,%.4f,%.4f,%.4f,%d,%d,%d,%.4f,%.3f\n', ...
        r.id, r.freq, r.n_conv, r.dt_mean_us, r.fs_eff_hz, ...
        r.measured_gain, r.gain_error_lsb, r.gain_error_mv, r.gain_error_pct, ...
        r.offset_zero_lsb, r.offset_zero_mv, r.offset_mid_lsb, r.offset_mid_mv, ...
        r.fs_error_lsb, r.fs_error_mv, r.fs_error_pct, r.n_wraps, ...
        r.dnl_hist_min, r.dnl_hist_max, r.dnl_hist_rms, ...
        r.inl_hist_min, r.inl_hist_max, r.inl_hist_rms, ...
        r.dnl_dir_min, r.dnl_dir_max, r.inl_dir_min, r.inl_dir_max, ...
        r.missing_codes_hist, r.is_mono_clean, r.is_mono_all, ...
        r.rmse_nowr_lsb, r.rmse_wave_mv);
end
fclose(fid);
fprintf('\nTabela salva em: %s\n', csv_out);

% =========================================================================
% GERAR GRAFICOS PNG DE ALTA RESOLUCAO
% =========================================================================
r_s500 = results{1};
r_t500 = results{2};
r_s1   = results{3};
r_t1   = results{4};

% --- FIGURA 1: Formas de onda 500 Hz (2 ciclos = 4 ms) com Rampa + Entrada + DAC ---
f1 = figure('visible', 'off', 'position', [100, 100, 1200, 720]);
subplot(2, 1, 1);
m1 = (r_s500.t_ws >= 0.002) & (r_s500.t_ws <= 0.006);
plot((r_s500.t_ws(m1)-0.002)*1e3, r_s500.vramp_ws(m1), 'color', [0.75 0.75 0.75], 'linewidth', 0.8); hold on;
plot((r_s500.t_ws(m1)-0.002)*1e3, r_s500.vin_ws(m1), 'b-', 'linewidth', 1.5);
plot((r_s500.t_ws(m1)-0.002)*1e3, r_s500.vdac_ws(m1), 'r-', 'linewidth', 1.3);
grid on; ylim([-0.2 5.3]); xlim([0 4]);
title('Senoidal 500 Hz — Entrada V_{in}, Rampa V(n1) e Saida DAC V(n37) (2 ciclos)');
xlabel('Tempo relativo (ms)'); ylabel('Tensao (V)');
legend('Rampa V(n1)', 'Entrada V_{in}', 'Saida DAC V(n37)', 'location', 'northeast');

subplot(2, 1, 2);
m2 = (r_t500.t_ws >= 0.002) & (r_t500.t_ws <= 0.006);
plot((r_t500.t_ws(m2)-0.002)*1e3, r_t500.vramp_ws(m2), 'color', [0.75 0.75 0.75], 'linewidth', 0.8); hold on;
plot((r_t500.t_ws(m2)-0.002)*1e3, r_t500.vin_ws(m2), 'b-', 'linewidth', 1.5);
plot((r_t500.t_ws(m2)-0.002)*1e3, r_t500.vdac_ws(m2), 'r-', 'linewidth', 1.3);
grid on; ylim([-0.2 5.3]); xlim([0 4]);
title('Triangular 500 Hz — Entrada V_{in}, Rampa V(n1) e Saida DAC V(n37) (2 ciclos)');
xlabel('Tempo relativo (ms)'); ylabel('Tensao (V)');
legend('Rampa V(n1)', 'Entrada V_{in}', 'Saida DAC V(n37)', 'location', 'northeast');
print(f1, fullfile(res_dir, 'fig1_waveforms_500hz.png'), '-dpng', '-r180');
close(f1);

% --- FIGURA 2: Formas de onda 1 Hz (1 ciclo completo) + Erro (Vdac - Vin) ---
f2 = figure('visible', 'off', 'position', [100, 100, 1200, 760]);
subplot(2, 2, 1);
plot(r_s1.t_ws, r_s1.vin_ws, 'b-', 'linewidth', 1.4); hold on;
plot(r_s1.t_ws, r_s1.vdac_ws, 'r-', 'linewidth', 1.0);
grid on; xlim([0.01 1.01]); ylim([-0.2 5.3]);
title('Senoidal 1 Hz — Entrada vs Saida DAC (pico 5V com overflow 255->0)');
xlabel('Tempo (s)'); ylabel('Tensao (V)');
legend('Entrada V_{in}', 'Saida DAC V(n37)', 'location', 'northeast');

subplot(2, 2, 2);
plot(r_t1.t_ws, r_t1.vin_ws, 'b-', 'linewidth', 1.4); hold on;
plot(r_t1.t_ws, r_t1.vdac_ws, 'r-', 'linewidth', 1.0);
grid on; xlim([0.01 1.01]); ylim([-0.2 5.3]);
title('Triangular 1 Hz — Entrada vs Saida DAC (pico 5V com overflow 255->0)');
xlabel('Tempo (s)'); ylabel('Tensao (V)');
legend('Entrada V_{in}', 'Saida DAC V(n37)', 'location', 'northeast');

subplot(2, 2, 3);
err_s1 = (r_s1.code_cs - min(255, r_s1.vin_cs/LSB_V));
plot(r_s1.t_cs, err_s1, 'k.', 'markersize', 3);
grid on; xlim([0.01 1.01]); ylim([-2 2]);
title('Senoidal 1 Hz — Erro de Conversao (faixa util, +-1 LSB)');
xlabel('Tempo (s)'); ylabel('Erro (LSB)');

subplot(2, 2, 4);
err_t1 = (r_t1.code_cs - min(255, r_t1.vin_cs/LSB_V));
plot(r_t1.t_cs, err_t1, 'k.', 'markersize', 3);
grid on; xlim([0.01 1.01]); ylim([-2 2]);
title('Triangular 1 Hz — Erro de Conversao (faixa util, +-1 LSB)');
xlabel('Tempo (s)'); ylabel('Erro (LSB)');
print(f2, fullfile(res_dir, 'fig2_waveforms_1hz.png'), '-dpng', '-r180');
close(f2);

% --- FIGURA 3: Curva de Transferencia Estatica (1 Hz) ---
f3 = figure('visible', 'off', 'position', [100, 100, 1200, 560]);
subplot(1, 2, 1);
plot(r_s1.vin_cs, r_s1.code_cs, 'b.', 'markersize', 3); hold on;
vx = linspace(0, 5, 256);
plot(vx, vx/LSB_V, 'k--', 'linewidth', 1.2);
plot(vx, r_s1.measured_gain*(vx/LSB_V) + r_s1.intercept_lsb, 'r-', 'linewidth', 1.2);
grid on; xlim([0 5.05]); ylim([-5 262]);
title(sprintf('Curva de Transferencia — Senoidal 1 Hz\nGanho=%.4f | Offset=%.2f LSB | FS=%.2f LSB', ...
      r_s1.measured_gain, r_s1.offset_zero_lsb, r_s1.fs_error_lsb));
xlabel('Tensao de Entrada V_{in} (V)'); ylabel('Codigo Digital (0..255)');
legend('Medido (LTspice)', 'Ideal (256/5V)', 'Regressao Linear', 'location', 'northwest');

subplot(1, 2, 2);
plot(r_t1.vin_cs, r_t1.code_cs, 'b.', 'markersize', 3); hold on;
plot(vx, vx/LSB_V, 'k--', 'linewidth', 1.2);
plot(vx, r_t1.measured_gain*(vx/LSB_V) + r_t1.intercept_lsb, 'r-', 'linewidth', 1.2);
grid on; xlim([0 5.05]); ylim([-5 262]);
title(sprintf('Curva de Transferencia — Triangular 1 Hz\nGanho=%.4f | Offset=%.2f LSB | FS=%.2f LSB', ...
      r_t1.measured_gain, r_t1.offset_zero_lsb, r_t1.fs_error_lsb));
xlabel('Tensao de Entrada V_{in} (V)'); ylabel('Codigo Digital (0..255)');
legend('Medido (LTspice)', 'Ideal (256/5V)', 'Regressao Linear', 'location', 'northwest');
print(f3, fullfile(res_dir, 'fig3_transfer_curve_1hz.png'), '-dpng', '-r180');
close(f3);

% --- FIGURA 4: DNL e INL em 1 Hz (Senoidal e Triangular) ---
codes = (0:255)';
f4 = figure('visible', 'off', 'position', [100, 100, 1200, 740]);
subplot(2, 2, 1);
plot(codes, r_s1.dnl_hist, 'b-', 'linewidth', 1.0); hold on;
if r_s1.has_dir, plot(codes, r_s1.dnl_dir, 'r--', 'linewidth', 0.9); end
plot([0 255], [0 0], 'k:');
grid on; xlim([0 255]);
title(sprintf('DNL — Senoidal 1 Hz (Hist: [%.2f, %+.2f] LSB)', r_s1.dnl_hist_min, r_s1.dnl_hist_max));
xlabel('Codigo'); ylabel('DNL (LSB)');
if r_s1.has_dir, legend('Histograma (IEEE 1241)', 'Transicoes Diretas', 'location', 'best'); end

subplot(2, 2, 2);
plot(codes, r_t1.dnl_hist, 'b-', 'linewidth', 1.0); hold on;
if r_t1.has_dir, plot(codes, r_t1.dnl_dir, 'r--', 'linewidth', 0.9); end
plot([0 255], [0 0], 'k:');
grid on; xlim([0 255]);
title(sprintf('DNL — Triangular 1 Hz (Hist: [%.2f, %+.2f] LSB)', r_t1.dnl_hist_min, r_t1.dnl_hist_max));
xlabel('Codigo'); ylabel('DNL (LSB)');
if r_t1.has_dir, legend('Histograma Uniforme', 'Transicoes Diretas', 'location', 'best'); end

subplot(2, 2, 3);
plot(codes, r_s1.inl_hist, 'b-', 'linewidth', 1.2); hold on;
if r_s1.has_dir, plot(codes, r_s1.inl_dir, 'r--', 'linewidth', 1.0); end
plot([0 255], [0 0], 'k:');
grid on; xlim([0 255]);
title(sprintf('INL — Senoidal 1 Hz (Hist: [%.2f, %+.2f] LSB)', r_s1.inl_hist_min, r_s1.inl_hist_max));
xlabel('Codigo'); ylabel('INL (LSB)');
if r_s1.has_dir, legend('Histograma (IEEE 1241)', 'Transicoes Diretas', 'location', 'best'); end

subplot(2, 2, 4);
plot(codes, r_t1.inl_hist, 'b-', 'linewidth', 1.2); hold on;
if r_t1.has_dir, plot(codes, r_t1.inl_dir, 'r--', 'linewidth', 1.0); end
plot([0 255], [0 0], 'k:');
grid on; xlim([0 255]);
title(sprintf('INL — Triangular 1 Hz (Hist: [%.2f, %+.2f] LSB)', r_t1.inl_hist_min, r_t1.inl_hist_max));
xlabel('Codigo'); ylabel('INL (LSB)');
if r_t1.has_dir, legend('Histograma Uniforme', 'Transicoes Diretas', 'location', 'best'); end
print(f4, fullfile(res_dir, 'fig4_dnl_inl_1hz.png'), '-dpng', '-r180');
close(f4);

% --- FIGURA 5: Curva de Transferencia + DNL/INL em 500 Hz (Efeito Dinamico) ---
f5 = figure('visible', 'off', 'position', [100, 100, 1200, 740]);
subplot(2, 2, 1);
plot(r_s500.vin_cs, r_s500.code_cs, 'b.', 'markersize', 5); hold on;
plot(vx, vx/LSB_V, 'k--', 'linewidth', 1.1);
grid on; xlim([0 5.05]); ylim([-5 262]);
title(sprintf('Transferencia — Senoidal 500 Hz (N=%d conv.)', r_s500.n_conv));
xlabel('V_{in} no instante de comparacao (V)'); ylabel('Codigo');

subplot(2, 2, 2);
plot(r_t500.vin_cs, r_t500.code_cs, 'b.', 'markersize', 5); hold on;
plot(vx, vx/LSB_V, 'k--', 'linewidth', 1.1);
grid on; xlim([0 5.05]); ylim([-5 262]);
title(sprintf('Transferencia — Triangular 500 Hz (N=%d conv.)', r_t500.n_conv));
xlabel('V_{in} no instante de comparacao (V)'); ylabel('Codigo');

subplot(2, 2, 3);
plot(codes, r_s500.dnl_hist, 'b-', 'linewidth', 1.0); hold on;
plot(codes, r_s500.inl_hist, 'r-', 'linewidth', 1.1);
grid on; xlim([0 255]);
title(sprintf('DNL / INL (Histograma) — Senoidal 500 Hz | Missing=%d', r_s500.missing_codes_hist));
xlabel('Codigo'); ylabel('LSB');
legend('DNL', 'INL', 'location', 'best');

subplot(2, 2, 4);
plot(codes, r_t500.dnl_hist, 'b-', 'linewidth', 1.0); hold on;
plot(codes, r_t500.inl_hist, 'r-', 'linewidth', 1.1);
grid on; xlim([0 255]);
title(sprintf('DNL / INL (Histograma) — Triangular 500 Hz | Missing=%d', r_t500.missing_codes_hist));
xlabel('Codigo'); ylabel('LSB');
legend('DNL', 'INL', 'location', 'best');
print(f5, fullfile(res_dir, 'fig5_analise_500hz.png'), '-dpng', '-r180');
close(f5);

fprintf('Todas as 5 figuras foram salvas em: %s\n', res_dir);
