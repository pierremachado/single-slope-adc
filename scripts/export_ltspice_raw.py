"""
export_ltspice_raw.py
Extrai os arquivos .raw do LTspice (ADC rampa simples) para:
  1) <nome>_conversoes.csv : eventos de conversao (t_s, vin_v, vramp_v, vdac_v, code, dt_conv_us)
  2) <nome>_waveform.csv   : forma de onda reamostrada uniformemente no tempo (t_s, vin_v, vramp_v, vdac_v, code)
Usa apenas biblioteca padrao Python (zero dependencias externas).
"""

import csv
import math
import os
import struct
import sys


def read_ltspice_raw(raw_path):
    with open(raw_path, "rb") as f:
        raw = f.read()

    if raw[:2] == b"T\x00":
        marker = "Binary:\n".encode("utf-16-le")
        idx = raw.find(marker)
        header = raw[:idx].decode("utf-16-le")
        data_start = idx + len(marker)
    else:
        marker = b"Binary:\n"
        idx = raw.find(marker)
        header = raw[:idx].decode("latin1")
        data_start = idx + len(marker)

    lines = header.splitlines()
    nvars = int([l for l in lines if l.startswith("No. Variables:")][0].split(":")[1])
    npts = int([l for l in lines if l.startswith("No. Points:")][0].split(":")[1])
    flags_line = [l for l in lines if l.startswith("Flags:")][0]
    is_double = "double" in flags_line

    var_names = []
    in_vars = False
    for l in lines:
        if l.startswith("Variables:"):
            in_vars = True
            continue
        if in_vars:
            parts = l.strip().split()
            if len(parts) >= 2:
                var_names.append(parts[1].lower())

    fmt = "<d" + ("d" if is_double else "f") * (nvars - 1)
    rec_size = struct.calcsize(fmt)
    return raw, data_start, npts, fmt, rec_size, var_names


def process_case(raw_path, out_dir, prefix, fs_uniform, t_end_limit=None):
    print(f"Processando {os.path.basename(raw_path)} ...")
    raw, data_start, npts, fmt, rec_size, var_names = read_ltspice_raw(raw_path)

    idx_n1 = var_names.index("v(n1)")
    idx_n9 = var_names.index("v(n9)")
    idx_n37 = var_names.index("v(n37)")
    idx_n5 = var_names.index("v(n5)")

    unpack = struct.Struct(fmt).unpack_from

    # 1) Extrair eventos de conversao (bordas de subida de V(n5) cruzando 2.5V)
    #    e capturar o codigo apos 200 ns (quando REG8 e DAC ja estabilizaram)
    events = []
    pending = None  # (t_edge, vin_edge, vramp_edge)
    prev_n5 = 0.0
    prev_t_edge = 0.0

    # Tambem preparar reamostragem uniforme em tempo (single pass - rapido em C via iter_unpack)
    dt_u = 1.0 / fs_uniform
    next_tu = 0.0
    wave_rows = []

    mv = memoryview(raw)[data_start : data_start + npts * rec_size]
    prev_t = None
    prev_vin = 0.0
    prev_vramp = 0.0
    prev_vdac = 0.0

    for rec in struct.Struct(fmt).iter_unpack(mv):
        t = abs(rec[0])
        if t_end_limit is not None and t > t_end_limit:
            break

        v_n1 = rec[idx_n1]
        v_n9 = rec[idx_n9]
        v_n37 = rec[idx_n37]
        v_n5 = rec[idx_n5]

        # Reamostragem uniforme (interpolacao linear para vin/vramp, ZOH para vdac)
        if prev_t is not None and next_tu <= t:
            denom = t - prev_t
            while next_tu <= t:
                alpha = (next_tu - prev_t) / denom if denom > 0.0 else 0.0
                vin_u = prev_vin + alpha * (v_n9 - prev_vin)
                vramp_u = prev_vramp + alpha * (v_n1 - prev_vramp)
                vdac_u = prev_vdac
                code_u = int(vdac_u * 51.0 + 0.5)
                if code_u < 0:
                    code_u = 0
                elif code_u > 255:
                    code_u = 255
                wave_rows.append((next_tu, vin_u, vramp_u, vdac_u, code_u))
                next_tu += dt_u

        # Se ha um evento pendente e ja passaram >= 200 ns, grava o DAC estabilizado
        if pending is not None and (t - pending[0]) >= 200e-9:
            t_e, vin_e, vramp_e = pending
            code = int(v_n37 * 51.0 + 0.5)
            if code < 0:
                code = 0
            elif code > 255:
                code = 255
            dt_conv_us = (t_e - prev_t_edge) * 1e6
            events.append((t_e, vin_e, vramp_e, v_n37, code, dt_conv_us))
            prev_t_edge = t_e
            pending = None

        # Detectar borda de subida de n5 (latch/reset)
        if prev_n5 < 2.5 and v_n5 >= 2.5 and pending is None:
            pending = (t, v_n9, v_n1)

        prev_n5 = v_n5
        prev_t = t
        prev_vin = v_n9
        prev_vramp = v_n1
        prev_vdac = v_n37

    os.makedirs(out_dir, exist_ok=True)
    conv_csv = os.path.join(out_dir, f"{prefix}_conversoes.csv")
    with open(conv_csv, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["t_s", "vin_v", "vramp_v", "vdac_v", "code", "dt_conv_us"])
        for r in events:
            w.writerow([f"{r[0]:.9e}", f"{r[1]:.6f}", f"{r[2]:.6f}", f"{r[3]:.6f}", r[4], f"{r[5]:.4f}"])

    wave_csv = os.path.join(out_dir, f"{prefix}_waveform.csv")
    with open(wave_csv, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["t_s", "vin_v", "vramp_v", "vdac_v", "code"])
        for r in wave_rows:
            w.writerow([f"{r[0]:.9e}", f"{r[1]:.6f}", f"{r[2]:.6f}", f"{r[3]:.6f}", r[4]])

    print(f"  -> {len(events)} conversoes salvas em {conv_csv}")
    print(f"  -> {len(wave_rows)} pontos uniformes salvos em {wave_csv}")


if __name__ == "__main__":
    base = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    sim_dir = os.path.join(base, "sim")
    out_dir = os.path.join(base, "exports")

    cases = [
        ("adc_seno_500hz.raw", "seno_500hz", 200000.0, 0.020),
        ("adc_tri_500hz.raw",  "tri_500hz",  200000.0, 0.020),
        ("adc_seno_1hz.raw",   "seno_1hz",   50000.0,  1.050),
        ("adc_tri_1hz.raw",    "tri_1hz",    50000.0,  1.050),
    ]
    for raw_name, prefix, fs_u, t_lim in cases:
        rp = os.path.join(sim_dir, raw_name)
        if os.path.exists(rp):
            process_case(rp, out_dir, prefix, fs_u, t_lim)
        else:
            print(f"AVISO: {rp} nao encontrado.")
