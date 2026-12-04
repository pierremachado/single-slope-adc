# Conversor Analógico-Digital de Rampa Simples (Single-Slope A/D Converter) (8 bits, 0–5 V)

Simulação no **LTspice**, extração de dados em **Python** e análise estática/dinâmica em **GNU Octave** de um conversor analógico-digital de **rampa simples (single-slope)** de 8 bits projetado originalmente no Falstad (`I1 = 0,5 mA`, `C1 = 47 nF`, `f_clk = 544,68 kHz`, `Vref = 5 V`).

## Integrantes

<table>
  <tr>
    <td align="center">
      <a href="https://github.com/julia-carneiro">
        <img src="https://github.com/julia-carneiro.png?size=100" width="80" alt="Júlia Carneiro Gonçalves de Souza" /><br />
        <sub><b>Júlia Carneiro Gonçalves de Souza</b></sub><br />
        <sub>@julia-carneiro</sub>
      </a>
    </td>
    <td align="center">
      <a href="https://github.com/Peuengcomp">
        <img src="https://github.com/Peuengcomp.png?size=100" width="80" alt="Pedro Lucas Fernandes de Souza" /><br />
        <sub><b>Pedro Lucas Fernandes de Souza</b></sub><br />
        <sub>@Peuengcomp</sub>
      </a>
    </td>
    <td align="center">
      <a href="https://github.com/pierremachado">
        <img src="https://github.com/pierremachado.png?size=100" width="80" alt="Pierre Machado Mendes Novaes" /><br />
        <sub><b>Pierre Machado Mendes Novaes</b></sub><br />
        <sub>@pierremachado</sub>
      </a>
    </td>
  </tr>
</table>

## Estrutura do Repositório

```text
single-slope-adc/
├── sim/
│   ├── falstad/               # Circuito original exportado do Falstad (.txt e .cir)
│   ├── adc_seno_500hz.cir     # Netlist LTspice otimizado (senoidal 500 Hz, 20 ms)
│   ├── adc_tri_500hz.cir      # Netlist LTspice otimizado (triangular 500 Hz, 20 ms)
│   ├── adc_seno_1hz.cir       # Netlist LTspice otimizado (senoidal 1 Hz, 1,05 s)
│   └── adc_tri_1hz.cir        # Netlist LTspice otimizado (triangular 1 Hz, 1,05 s)
├── scripts/
│   ├── export_ltspice_raw.py  # Extrai os .raw do LTspice para CSV (conversões e forma de onda)
│   └── analise_adc_rampa.m    # Análise em Octave (ganho, offset, FS, DNL, INL, monotonicidade)
├── exports/                   # Dados extraídos em CSV (prontos para análise sem rodar LTspice)
├── results/                   # Figuras PNG e tabela consolidada (resumo_metricas.csv)
└── docs/
    ├── relatorio-adc-rampa-simples/
    └── apresentacao-adc-rampa-simples/
```

## Como Reproduzir

1. **Simular no LTspice** (opcional — os CSVs extraídos já estão em `exports/`):

   ```powershell
   LTspice.exe -b sim\adc_seno_500hz.cir
   LTspice.exe -b sim\adc_tri_500hz.cir
   LTspice.exe -b sim\adc_seno_1hz.cir
   LTspice.exe -b sim\adc_tri_1hz.cir
   ```

   *(Os arquivos `.raw` gerados têm até ~320 MB e ficam ignorados pelo `.gitignore`.)*

2. **Exportar os `.raw` para CSV (Python 3, sem dependências externas):**

   ```powershell
   py scripts\export_ltspice_raw.py
   ```

3. **Executar a análise completa e gerar os gráficos (GNU Octave):**

   ```powershell
   octave --no-gui scripts\analise_adc_rampa.m
   ```
