# -*- coding: utf-8 -*-

import csv
from pathlib import Path

import matplotlib.pyplot as plt


DIR = Path(__file__).resolve().parent
CSV_FILE = DIR / "variant6_min_fuel.csv"


def read_rows():
    if not CSV_FILE.exists():
        raise FileNotFoundError(
            f"Не найден файл расчёта: {CSV_FILE}\n"
            "Сначала запустите программу C++."
        )

    with CSV_FILE.open("r", newline="", encoding="utf-8") as handle:
        rows = list(csv.DictReader(handle))

    if not rows:
        raise ValueError("CSV-файл пустой.")

    required = {
        "time_s",
        "altitude_m",
        "velocity_kmh",
        "distance_m",
        "fuel_kg",
        "alpha_deg",
    }

    missing = required - set(rows[0])
    if missing:
        raise ValueError(f"В CSV не хватает столбцов: {', '.join(sorted(missing))}")

    return rows


def values(rows, key):
    return [float(row[key]) for row in rows]


def make_plots():
    rows = read_rows()

    distance_km = [x / 1000.0 for x in values(rows, "distance_m")]

    plots = [
        {
            "key": "vh",
            "x": values(rows, "velocity_kmh"),
            "y": values(rows, "altitude_m"),
            "xlabel": "Скорость, км/ч",
            "ylabel": "Высота, м",
            "title": "Оптимальная траектория: высота от скорости",
            "file": "variant6_vh.png",
        },
        {
            "key": "alpha",
            "x": values(rows, "time_s"),
            "y": values(rows, "alpha_deg"),
            "xlabel": "Время, с",
            "ylabel": "Угол атаки, град",
            "title": "Угол атаки во времени",
            "file": "variant6_alpha.png",
        },
        {
            "key": "altitude",
            "x": distance_km,
            "y": values(rows, "altitude_m"),
            "xlabel": "Пройденный путь, км",
            "ylabel": "Высота, м",
            "title": "Высота вдоль маршрута",
            "file": "variant6_altitude.png",
        },
        {
            "key": "fuel",
            "x": distance_km,
            "y": values(rows, "fuel_kg"),
            "xlabel": "Пройденный путь, км",
            "ylabel": "Израсходовано топлива, кг",
            "title": "Расход топлива вдоль маршрута",
            "file": "variant6_fuel.png",
        },
    ]

    plt.rcParams["font.size"] = 10

    # Общий рисунок 2×2.
    fig, axes = plt.subplots(2, 2, figsize=(11, 8))
    for ax, plot in zip(axes.flat, plots):
        ax.plot(plot["x"], plot["y"], "o-", color="#237a57")
        ax.set_title(plot["title"])
        ax.set_xlabel(plot["xlabel"])
        ax.set_ylabel(plot["ylabel"])
        ax.grid(True)

    fig.suptitle("Ту-154, вариант 6 — минимум расхода топлива")
    fig.tight_layout()
    combined = DIR / "variant6_plots.png"
    fig.savefig(combined, dpi=160)
    plt.close(fig)
    print(f"Создано: {combined}")

    # Отдельные графики.
    for plot in plots:
        fig, ax = plt.subplots(figsize=(7, 5))
        ax.plot(plot["x"], plot["y"], "o-", color="#237a57")
        ax.set_title(plot["title"])
        ax.set_xlabel(plot["xlabel"])
        ax.set_ylabel(plot["ylabel"])
        ax.grid(True)
        fig.tight_layout()

        output = DIR / plot["file"]
        fig.savefig(output, dpi=160)
        plt.close(fig)
        print(f"Создано: {output}")


if __name__ == "__main__":
    make_plots()
