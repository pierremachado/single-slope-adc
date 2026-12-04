% =========================================================================
% ANALISE_FFT_RECONSTRUCAO_500HZ.M
% Analise espectral (FFT) e reconstrucao com filtros reais (Butterworth)
% dos sinais de 500 Hz (Senoidal e Triangular) do ADC de Rampa Simples.
% Gera duas figuras limpas (1x2) para uso como apendice na apresentacao:
%   - results/fig6a_fft_500hz.png
%   - results/fig6b_reconstrucao_500hz.png
% =========================================================================

clear; clc; close all;
pkg load signal;
graphics_toolkit("gnuplot");

script_dir = fileparts(mfilename('fullpath'));
base_dir   = fileparts(script_dir);
exp_dir    = fullfile(base_dir, 'exports');
res_dir    = fullfile(base_dir, 'results');
if ~exist(res_dir, 'dir'), mkdir(res_dir); end

% --- Auxiliar: aplica filtro SOS causal (real) ---
function y = apply_sos_causal(sos, g, x)
    y = g * x;
    for k = 1:rows(sos)
        y = filter(sos(k, 1:3), sos(k, 4:6), y);
    end
end

% --- Auxiliar: resposta em frequencia de SOS ---
function H = sos_freqz(sos, g, f, fs)
    w = 2 * pi * f / fs;
    z1 = exp(-1i * w);
    z2 = exp(-2i * w);
    H = g * ones(size(f));
    for k = 1:rows(sos)
        num = sos(k,1) + sos(k,2)*z1 + sos(k,3)*z2;
        den = sos(k,4) + sos(k,5)*z1 + sos(k,6)*z2;
        H = H .* (num ./ den);
    end
end

% --- Auxiliar: estima atraso por correlacao e retorna sinal alinhado ---
function [best_rmse_mv, best_lag_us, best_sig] = align_rmse(sig, ref, dt_s, mlag)
    best_e = inf; best_l = 0;
    n = length(ref);
    for lag = -mlag:mlag
        if lag >= 0
            s1 = sig((1+lag):n); r1 = ref(1:(n-lag));
        else
            s1 = sig(1:(n+lag)); r1 = ref((1-lag):n);
        end
        e = sqrt(mean((s1 - r1).^2));
        if e < best_e
            best_e = e; best_l = lag;
        end
    end
    best_rmse_mv = best_e * 1e3;
    best_lag_us  = best_l * dt_s * 1e6;
    best_sig     = circshift(sig, -best_l);
end

% --- Auxiliar: calcula THD (2a a 10a harmonica de 500 Hz) ---
function thd_pct = calc_thd(f_vec, X_vec)
    [~, i1] = min(abs(f_vec - 500));
    A1 = X_vec(i1);
    h_pow = 0;
    for h = 2:10
        [~, ih] = min(abs(f_vec - 500*h));
        h_pow = h_pow + X_vec(ih)^2;
    end
    thd_pct = 100 * sqrt(h_pow) / A1;
end

% --- Auxiliar: desenha caixa de legenda limpa (funciona em gnuplot e qt) ---
function draw_legend_box(ax_xlim, ax_ylim, pos_mode, items)
    % items: cell array of structs with fields: label, color, style, lw, marker
    n = numel(items);
    xr = ax_xlim(2) - ax_xlim(1);
    yr = ax_ylim(2) - ax_ylim(1);

    if strcmp(pos_mode, 'top2')
        % Legenda horizontal em 2 colunas acima das ondas (nao cobre nenhum pico!)
        ncols = 2;
        nrows = ceil(n / 2);
        box_w = 0.95 * xr;
        row_h = 0.058 * yr;
        pad_y = 0.022 * yr;
        box_h = nrows * row_h + 2 * pad_y;
        x0 = ax_xlim(1) + 0.025 * xr;
        y0 = ax_ylim(2) - box_h - 0.020 * yr;

        patch([x0, x0+box_w, x0+box_w, x0], [y0, y0, y0+box_h, y0+box_h], ...
              [1 1 1], 'EdgeColor', [0.75 0.75 0.78], 'LineWidth', 0.8);

        col_w = box_w / ncols;
        for k = 1:n
            it = items{k};
            r = ceil(k / ncols);
            c = mod(k - 1, ncols);
            yk = y0 + box_h - pad_y - (r - 0.5) * row_h;
            xc = x0 + c * col_w;
            x_l1 = xc + 0.025 * xr;
            x_l2 = xc + 0.085 * xr;
            plot([x_l1, x_l2], [yk, yk], 'Color', it.color, 'LineStyle', it.style, 'LineWidth', it.lw);
            if isfield(it, 'marker') && ~strcmp(it.marker, 'none')
                plot(0.5*(x_l1+x_l2), yk, 'Color', it.color, 'Marker', it.marker, ...
                     'MarkerFaceColor', it.color, 'MarkerSize', 4.5, 'LineStyle', 'none');
            end
            text(x_l2 + 0.015 * xr, yk, it.label, 'FontSize', 8.5, 'Color', [0.12 0.12 0.14], ...
                 'VerticalAlignment', 'middle', 'HorizontalAlignment', 'left');
        end
        return;
    end

    box_w = 0.56 * xr;
    row_h = 0.062 * yr;
    pad_y = 0.024 * yr;
    box_h = n * row_h + 2 * pad_y;

    x0 = ax_xlim(2) - box_w - 0.025 * xr;
    y0 = ax_ylim(2) - box_h - 0.025 * yr;

    patch([x0, x0+box_w, x0+box_w, x0], [y0, y0, y0+box_h, y0+box_h], ...
          [1 1 1], 'EdgeColor', [0.75 0.75 0.78], 'LineWidth', 0.8);

    for k = 1:n
        it = items{k};
        yk = y0 + box_h - pad_y - (k - 0.5) * row_h;
        x_l1 = x0 + 0.03 * xr;
        x_l2 = x0 + 0.11 * xr;
        plot([x_l1, x_l2], [yk, yk], 'Color', it.color, 'LineStyle', it.style, 'LineWidth', it.lw);
        if isfield(it, 'marker') && ~strcmp(it.marker, 'none')
            plot(0.5*(x_l1+x_l2), yk, 'Color', it.color, 'Marker', it.marker, ...
                 'MarkerFaceColor', it.color, 'MarkerSize', 4.5, 'LineStyle', 'none');
        end
        text(x_l2 + 0.02 * xr, yk, it.label, 'FontSize', 8.8, 'Color', [0.12 0.12 0.14], ...
             'VerticalAlignment', 'middle', 'HorizontalAlignment', 'left');
    end
end

cases = {
    struct('id', 'seno_500hz', 'label', 'Senoidal 500 Hz');
    struct('id', 'tri_500hz',  'label', 'Triangular 500 Hz');
};

data = cell(2, 1);

for idx = 1:2
    c = cases{idx};
    W = dlmread(fullfile(exp_dir, [c.id, '_waveform.csv']), ',', 1, 0);
    t    = W(:, 1);
    vin  = W(:, 2);
    vdac = W(:, 4);

    dt = mean(diff(t));
    fs = 1 / dt; % 200 kHz

    % Regime permanente: 9 ciclos (t = 2..20 ms)
    mask_ss = (t >= 0.002 - 1e-12) & (t < 0.020 - 1e-12);
    vin_ss  = vin(mask_ss);
    vdac_ss = vdac(mask_ss);
    N       = length(vin_ss);

    f_fft = (0:(N/2))' * (fs / N);
    X_in  = abs(fft(vin_ss)) / N;  X_in(2:end-1)  = 2 * X_in(2:end-1);  X_in  = X_in(1:(N/2+1));
    X_dac = abs(fft(vdac_ss)) / N; X_dac(2:end-1) = 2 * X_dac(2:end-1); X_dac = X_dac(1:(N/2+1));

    dc_dac = mean(vdac_ss);

    % 1) Passa-Banda Real: Butterworth 4a ordem total (300-700 Hz)
    [z_bp, p_bp, k_bp] = butter(2, [300 700] / (fs/2), 'bandpass');
    [sos_bp, g_bp] = zp2sos(z_bp, p_bp, k_bp);
    y_bp_causal = apply_sos_causal(sos_bp, g_bp, vdac - dc_dac) + dc_dac;

    % 2) Passa-Baixas Real: Butterworth 4a ordem (fc = 1,8 kHz)
    [z_lp, p_lp, k_lp] = butter(4, 1800 / (fs/2), 'low');
    [sos_lp, g_lp] = zp2sos(z_lp, p_lp, k_lp);
    y_lp_causal = apply_sos_causal(sos_lp, g_lp, vdac - dc_dac) + dc_dac;

    % Regime permanente dos filtros (ultimos 4 ciclos: t = 12..20 ms)
    mask_eval = (t >= 0.012 - 1e-12) & (t < 0.020 - 1e-12);
    t_ev   = t(mask_eval);
    vin_ev = vin(mask_eval);
    dac_ev = vdac(mask_eval);
    bp_ev  = y_bp_causal(mask_eval);
    lp_ev  = y_lp_causal(mask_eval);

    Nev  = length(t_ev);
    f_ev = (0:(Nev/2))' * (fs / Nev);
    X_bp = abs(fft(bp_ev)) / Nev; X_bp(2:end-1) = 2 * X_bp(2:end-1); X_bp = X_bp(1:(Nev/2+1));
    X_lp = abs(fft(lp_ev)) / Nev; X_lp(2:end-1) = 2 * X_lp(2:end-1); X_lp = X_lp(1:(Nev/2+1));

    [rmse_bp_al, lag_bp_us, bp_al_ev] = align_rmse(bp_ev, vin_ev, dt, 200);
    [rmse_lp_al, lag_lp_us, lp_al_ev] = align_rmse(lp_ev, vin_ev, dt, 200);

    s = struct();
    s.label   = c.label;
    s.f_fft   = f_fft; s.X_in = X_in; s.X_dac = X_dac;
    s.t_ev    = t_ev;  s.vin_ev = vin_ev; s.dac_ev = dac_ev;
    s.bp_ev   = bp_ev; s.bp_al = bp_al_ev; s.lp_al = lp_al_ev;
    s.H_bp    = abs(sos_freqz(sos_bp, g_bp, f_fft, fs));
    s.H_lp    = abs(sos_freqz(sos_lp, g_lp, f_fft, fs));
    s.thd_dac = calc_thd(f_fft, X_dac);
    s.thd_bp  = calc_thd(f_ev,  X_bp);
    s.rmse_bp_al = rmse_bp_al; s.lag_bp_us = lag_bp_us;
    s.rmse_lp_al = rmse_lp_al; s.lag_lp_us = lag_lp_us;
    [~, i1k]  = min(abs(f_fft - 1000));
    s.a2_dac  = X_dac(i1k);
    data{idx} = s;
end

% Paleta harmonizada com a apresentacao
COL_AZUL    = [0.13 0.31 0.78]; % #2150C8
COL_VERM    = [0.78 0.22 0.18]; % #C7382E
COL_VERDE   = [0.09 0.52 0.27]; % #178545
COL_LARANJA = [0.85 0.42 0.05]; % #D96B0D
COL_CINZA   = [0.72 0.72 0.76]; % fundo discreto (escada DAC)

% =========================================================================
% FIGURA 6A: FFT DOS SINAIS DE 500 Hz (1x2)
% =========================================================================
fa = figure('Visible', 'off', 'Position', [50 50 1400 540]);
set(fa, '__graphics_toolkit__', 'gnuplot');

for idx = 1:2
    s = data{idx};
    subplot(1, 2, idx);
    hold on;

    m_f   = (s.f_fft >= 50) & (s.f_fft <= 4200);
    f_khz = s.f_fft(m_f) / 1e3;
    xd    = s.X_dac(m_f);
    xi    = s.X_in(m_f);
    md    = xd > 0.02;
    mi    = xi > 0.02;

    % Curva do filtro primeiro (fundo limpo)
    plot(f_khz, s.H_bp(m_f) * 2.5, 'Color', COL_VERDE, 'LineWidth', 1.8);
    if idx == 2
        plot(f_khz, s.H_lp(m_f) * 2.5, 'Color', COL_LARANJA, 'LineStyle', '--', 'LineWidth', 1.7);
    end

    % Hastes da entrada (azul, leve deslocamento para esquerda para nao sobrepor)
    fi_pts = f_khz(mi) - 0.035;
    xi_pts = xi(mi);
    for k = 1:length(fi_pts)
        plot([fi_pts(k), fi_pts(k)], [0, xi_pts(k)], 'Color', COL_AZUL, 'LineWidth', 2.2);
    end
    plot(fi_pts, xi_pts, 'o', 'Color', COL_AZUL, 'MarkerFaceColor', COL_AZUL, 'MarkerSize', 5.5);

    % Hastes da saida DAC (vermelho, leve deslocamento para direita)
    fd_pts = f_khz(md) + 0.035;
    xd_pts = xd(md);
    for k = 1:length(fd_pts)
        plot([fd_pts(k), fd_pts(k)], [0, xd_pts(k)], 'Color', COL_VERM, 'LineWidth', 2.2);
    end
    plot(fd_pts, xd_pts, 's', 'Color', COL_VERM, 'MarkerFaceColor', COL_VERM, 'MarkerSize', 5.0);

    % Anotacao direta na 2a harmonica espuria (1 kHz) - sem \n para gnuplot
    text(1.22, s.a2_dac + 0.25, sprintf('2a harm. espuria (1 kHz: %.2f V)', s.a2_dac), ...
         'Color', COL_VERM, 'FontSize', 8.5, 'HorizontalAlignment', 'left');
    plot([1.05, 1.20], [s.a2_dac + 0.04, s.a2_dac + 0.21], 'Color', COL_VERM, 'LineWidth', 1.1);

    xlim([0 4.2]); ylim([0 2.95]);
    grid on;
    xlabel('Frequencia (kHz)');
    ylabel('Amplitude de pico (V)');
    title(sprintf('FFT - %s (componentes AC)', s.label));

    % Caixa de legenda limpa
    leg = {
        struct('label', 'Entrada V_{in}',                               'color', COL_AZUL,  'style', '-',  'lw', 2.0, 'marker', 'o');
        struct('label', sprintf('Saida DAC (THD = %.1f%%)', s.thd_dac), 'color', COL_VERM,  'style', '-',  'lw', 2.0, 'marker', 's');
        struct('label', 'Passa-Banda 300-700 Hz (|H|)',                 'color', COL_VERDE, 'style', '-',  'lw', 1.8, 'marker', 'none');
    };
    if idx == 2
        leg{end+1} = struct('label', 'Passa-Baixas 1,8 kHz (|H|)', 'color', COL_LARANJA, 'style', '--', 'lw', 1.7, 'marker', 'none');
    end
    draw_legend_box([0 4.2], [0 2.95], 'ne', leg);
    hold off;
end

out_a = fullfile(res_dir, 'fig6a_fft_500hz.png');
print(fa, out_a, '-dpng', '-r220');
close(fa);

% =========================================================================
% FIGURA 6B: RECONSTRUCAO NO TEMPO COM FILTROS REAIS (1x2)
% =========================================================================
fb = figure('Visible', 'off', 'Position', [50 50 1400 540]);
set(fb, '__graphics_toolkit__', 'gnuplot');

% --- Subplot 1: Senoidal 500 Hz (apenas 3 curvas limpas!) ---
s1 = data{1};
subplot(1, 2, 1);
hold on;
m_2c = (s1.t_ev >= 0.014) & (s1.t_ev <= 0.018);
t_ms = (s1.t_ev(m_2c) - 0.014) * 1e3;

plot(t_ms, s1.dac_ev(m_2c), 'Color', COL_CINZA, 'LineWidth', 1.3);
plot(t_ms, s1.vin_ev(m_2c), 'Color', COL_AZUL,  'LineStyle', '--', 'LineWidth', 1.8);
plot(t_ms, s1.bp_ev(m_2c),  'Color', COL_VERDE, 'LineWidth', 2.2);

xlim([0 4]); ylim([-0.35 6.35]);
set(gca, 'YTick', 0:1:5);
grid on;
xlabel('Tempo relativo (ms)');
ylabel('Tensao (V)');
title(sprintf('Senoidal 500 Hz - Passa-Banda Real (THD %.1f%% -> %.1f%%)', s1.thd_dac, s1.thd_bp));

leg1 = {
    struct('label', 'Saida DAC (escada)',                                     'color', COL_CINZA, 'style', '-',  'lw', 1.6, 'marker', 'none');
    struct('label', 'Entrada V_{in}',                                         'color', COL_AZUL,  'style', '--', 'lw', 1.8, 'marker', 'none');
    struct('label', sprintf('Passa-Banda real (atraso %.0f us)', s1.lag_bp_us), 'color', COL_VERDE, 'style', '-',  'lw', 2.2, 'marker', 'none');
};
draw_legend_box([0 4], [-0.35 6.35], 'top2', leg1);
hold off;

% --- Subplot 2: Triangular 500 Hz (Passa-Banda vs Passa-Baixas, alinhados) ---
s2 = data{2};
subplot(1, 2, 2);
hold on;
m_2c = (s2.t_ev >= 0.014) & (s2.t_ev <= 0.018);
t_ms = (s2.t_ev(m_2c) - 0.014) * 1e3;

plot(t_ms, s2.dac_ev(m_2c), 'Color', COL_CINZA,   'LineWidth', 1.1);
plot(t_ms, s2.vin_ev(m_2c), 'Color', COL_AZUL,    'LineStyle', '--', 'LineWidth', 1.8);
plot(t_ms, s2.bp_al(m_2c),  'Color', COL_VERDE,   'LineWidth', 2.0);
plot(t_ms, s2.lp_al(m_2c),  'Color', COL_LARANJA, 'LineWidth', 2.0);

xlim([0 4]); ylim([-0.35 6.35]);
set(gca, 'YTick', 0:1:5);
grid on;
xlabel('Tempo relativo (ms)');
ylabel('Tensao (V)');
title('Triangular 500 Hz - Passa-Banda vs. Passa-Baixas (alinhados)');

leg2 = {
    struct('label', 'Saida DAC (escada)',                                 'color', COL_CINZA,   'style', '-',  'lw', 1.5, 'marker', 'none');
    struct('label', 'Entrada V_{in}',                                     'color', COL_AZUL,    'style', '--', 'lw', 1.8, 'marker', 'none');
    struct('label', sprintf('Passa-Banda 300-700 Hz (%.0f mV)', s2.rmse_bp_al), 'color', COL_VERDE,   'style', '-',  'lw', 2.0, 'marker', 'none');
    struct('label', sprintf('Passa-Baixas 1,8 kHz (%.0f mV)', s2.rmse_lp_al),   'color', COL_LARANJA, 'style', '-',  'lw', 2.0, 'marker', 'none');
};
draw_legend_box([0 4], [-0.35 6.35], 'top2', leg2);
hold off;

out_b = fullfile(res_dir, 'fig6b_reconstrucao_500hz.png');
print(fb, out_b, '-dpng', '-r220');
close(fb);

fprintf('Figuras salvas:\n  %s\n  %s\n', out_a, out_b);
