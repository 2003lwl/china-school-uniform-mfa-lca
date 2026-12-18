"""Reproduce the retirement-node breakdown and the quantities reported in Table S5a."""
import argparse
import csv
import json
import math
from pathlib import Path


def derive(directory):
    record = json.loads((directory / "analysis.json").read_text(encoding="utf8"))
    benchmark = 2330.0  # 10,000 tonnes; Ma (2025), WTO TESSD slide 5, manuscript reference 58.
    annual = []
    for year in record["final_mass"]:
        events = {name: year[key] for name, key in (
            ("primary_grade3", "grade3"), ("primary_graduation", "p_grad"),
            ("junior_secondary_graduation", "j_grad"), ("general_senior_secondary_graduation", "h_grad"),
        )}
        assert math.isclose(math.fsum(events.values()), year["P"], abs_tol=1e-9)
        node_masses = {name + "_10kt": count * year["A"] / year["P"] for name, count in events.items()}
        assert math.isclose(math.fsum(node_masses.values()), year["A"], abs_tol=1e-10)
        annual.append({
            "year": year["year"],
            **node_masses,
            "scheduled_retirement_10kt": year["A"],
            "potential_generation_10kt": year["W"],
            "enrollment_10000_students": year["N"],
            "potential_generation_kg_per_student": year["W"] * 1000 / year["N"],
        })
    mass = math.fsum(row["potential_generation_10kt"] for row in annual)
    enrollment = math.fsum(row["enrollment_10000_students"] for row in annual)
    mass_2023 = next(row["potential_generation_10kt"] for row in annual if row["year"] == 2023)
    summary = {
        "study_period_total_10kt": mass,
        "study_period_student_years_10000": enrollment,
        "study_period_kg_per_student_year": mass * 1000 / enrollment,
        "benchmark_year": 2023,
        "national_textile_waste_10kt": benchmark,
        "potential_uniform_generation_benchmark_year_10kt": mass_2023,
        "same_year_ratio_percent": mass_2023 / benchmark * 100,
        "benchmark_reference": 58,
        "benchmark_source": "https://www.wto.org/english/tratop_e/tessd_e/09_circ_economy_presentation_by_china.pdf#page=5",
    }
    return annual, summary


def write_results(directory):
    annual, summary = derive(directory)
    with (directory / "retirement_nodes_and_per_student.csv").open("w", encoding="utf-8-sig", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(annual[0]))
        writer.writeheader()
        writer.writerows(annual)
    (directory / "retirement_summary.json").write_text(
        json.dumps({"annual": annual, "summary": summary}, ensure_ascii=False, indent=2) + "\n",
        encoding="utf8",
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--results", type=Path, required=True)
    write_results(parser.parse_args().results)
