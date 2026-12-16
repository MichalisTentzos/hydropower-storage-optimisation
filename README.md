# When should a hydropower plant store water?

**Michail Tentzos · Mechanical Engineer**  
Greek Day-Ahead Market (DAM) · 2024–2025 · Python · Dynamic programming

I worked on a project to assess whether adding water storage to an existing run-of-river hydropower plant could increase its electricity sales revenue. For this case study, I changed plant parameters and rescaled generation records to protect confidentiality. I kept the historical Greek market prices and the timing of the original power measurements.

**The first two tanks captured about 89% of the extra revenue available with three in both years.** The third tank still added around €84,000 per year before costs in the model.

[See the results](#how-much-did-each-tank-add) · [Explore the notebook](Hydro_DAM.ipynb) · [Read the mathematics](FORMULATION.md)

## Why store water at midday?

Without storage, the plant generates electricity as water arrives. High output from other renewables, particularly [solar PV around midday](https://www.iea.org/files/999a6e0f-c70a-43a2-a3c9-7b0ad1612792/ScalingupDemandFlexibilityFrompeakmanagementtoefficientsystemoperation.pdf#page=51), can push market prices down. If prices rise in the evening, it can pay to save water for those hours. Gravity fills the tanks, so the plant needs no pumps.

| Mode | Where does the water go? | Electrical output |
|---|---|---|
| Normal | River water flows directly to the turbine. Stored water stays in the tanks. | Varies with river flow |
| Fill | Incoming water fills the tanks until they are full. | 0 MW |
| Discharge | Stored water supplements the river flow until the tanks are empty. | Target of 7.75 MW, close to the 8.025 MW maximum |

**How to read the chart** — Follow the three panels from top to bottom. During the green periods, the plant gives up low-priced sales and the stored volume rises. During the amber periods, the plant sells more electricity and the tanks empty.

![Market price, plant output and stored water over 24 hours](results/dispatch_day.png)

This 36,000 m³ example starts at 02:00 Greek time on 14 July 2024. I selected it from the [three-day window with the greatest revenue gain](results/dispatch_window.png) among 122 non-overlapping blocks in the 2024 simulation. It illustrates an unusually favourable period.

## How much did each tank add?

I compared the plant without storage against one, two and three tanks of 12,000 m³ each. The tanks operate as a single reservoir. For each year, I used the same prices and estimated inflows across all four configurations. The optimiser schedules complete cycles at 15-minute resolution using a full year of prices and flows.

| Total storage | 2024 added revenue | 2024 extra from last tank | 2025 added revenue | 2025 extra from last tank |
|---:|---:|---:|---:|---:|
| 0 m³ | €0 | — | €0 | — |
| 12,000 m³ | €400,120 | €400,120 | €418,204 | €418,204 |
| 24,000 m³ | €662,823 | €262,704 | €690,648 | €272,444 |
| 36,000 m³ | €747,111 | €84,287 | €774,210 | €83,562 |

“Added revenue” measures the increase over the plant without storage. The last tank’s contribution is the difference from the previous size. Values are rounded independently to the nearest euro.

![Total and marginal annual gross revenue by storage capacity](results/capacity_value.png)

**Why does each additional tank earn less?** Price peaks only last a few hours. Once the turbine reaches its output limit, more stored water can extend generation into less valuable hours. In both years, three tanks produced the highest gross revenue of the options tested, even though annual electricity generation fell slightly compared with the no-storage case.

**Would I build the third tank?** Its additional gross revenue was €84,287 in 2024 and €83,562 in 2025. I would compare those amounts with annualised construction and operating costs and test the schedule with realistic forecasts. Perfect foresight makes these estimates optimistic.

[Annual results](results/annual_summary.csv) · [Monthly results](results/monthly_summary.csv) · [Monthly storage value](results/monthly_uplift.png)

## Data and confidentiality

The case study combines historical HEnEx clearing prices with rescaled operating records. The figures describe the modified plant. The original measurements, input price files and company software are excluded. The code here implements the portfolio model.

I estimated turbine flow from power using the inverse Pelton curve. To test how missing readings affect the result, I replaced missing flows with zero in a separate run. The dashed lines above show that sensitivity. The third tank still added about €80,400 in 2024 and €82,300 in 2025.

<details>
<summary>Water flow diagram</summary>

```mermaid
flowchart LR
    A[River intake] --> B[Flow diversion]
    B -->|Direct flow| C[Penstock]
    B -->|Filling| D[Storage tanks]
    D -->|Discharge| C
    C --> E[Pelton turbine]
    E --> F[Electricity grid]
```

</details>

<details>
<summary>Plant parameters and water flow estimates</summary>

| Parameter | Model value |
|---|---|
| Turbine | Two-nozzle Pelton |
| Maximum electrical output | 8.025 MW |
| Gross head | 234.43 m |
| Design flow | 4.25 m³/s |
| Discharge target | 7.75 MW at 4.055 m³/s |
| Usable storage | 0, 12,000, 24,000 or 36,000 m³ |
| Time step | 15 minutes |
| Optimisation | Full-year dynamic programming with perfect foresight |

## From generation to flow

A two-nozzle Pelton efficiency curve approximated from [ESHA, Figure 6.30 and Table 6.7](https://www.rescoop.eu/uploads/rescoop/downloads/Part_2_ESHA_Guide_on_how_to_develop_a_small_hydropower_plant.pdf#page=32) converts flow to power. Inverting it estimates turbine flow. Spill and outages make actual river inflow uncertain.

![Turbine efficiency and power](results/power_flow_curve.png)

In the annual power and flow charts below, orange points indicate imputed values. A 24-hour rolling mean helps visual interpretation. The optimiser receives quarter-hourly values. The dashed lines in the capacity chart show the sensitivity to assuming zero inflow during gaps.

![Power and estimated flow for 2024](results/baseline_2024.png)
![Power and estimated flow for 2025](results/baseline_2025.png)

[Flow quality, 2024](results/inflow_2024.png) · [Flow quality, 2025](results/inflow_2025.png) · [Quality counts](results/data_quality.csv) · [Power curve data](results/pelton_curve.csv) · [Monthly storage value](results/monthly_uplift.png)

## Greek day-ahead prices

The charts show daily means and a trailing 30-day mean. The optimisation uses the original clearing prices on the 15-minute grid, repeating hourly prices over their four delivery intervals.

![Greek DAM in 2024](results/dam_2024.png)
![Greek DAM in 2025](results/dam_2025.png)

</details>

## Run the analysis

[![Open in Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/MichalisTentzos/hydropower-storage-optimisation/blob/main/Hydro_DAM.ipynb)

**Without any files**, run all cells to check annual totals and marginal revenue from the monthly summaries. The notebook includes the full solver. Recalculating the historical schedules requires the authorised input files.

The [Python solver](hydro.py) uses backward induction to compare normal operation with complete cycles. The [test suite](tests/test_hydro.py) checks the solution against exhaustive enumeration on 50 small cases.

For a full run, place the authorised local_data directory beside the repository folder. Use Python 3.12 from the repository root.

    python -m pip install -r requirements.txt
    python -m unittest discover -s tests -v
    python study.py

The notebook recognises the same directory layout. An alternative input folder can be set in the notebook or with `python study.py --source PATH`. Keep restricted inputs and local_results outside version control.

| File under local_data | Required columns |
|---|---|
| inputs/YYYY.csv.gz | timestamp_utc, observed_power_mw, q_est_m3s, baseline_mw |
| prices/YYYY.csv | utc_start, dam_eur_mwh |

Use delivery years 2024 and 2025 with continuous UTC timestamps and Brussels delivery-year boundaries. The code infers flow from scaled power. The last two columns of the power file serve as checks only. The historical input files are excluded from this repository.
