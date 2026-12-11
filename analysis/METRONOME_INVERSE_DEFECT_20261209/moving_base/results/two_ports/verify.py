"""Check the saved three-grid experiment and reproduce the 12 readout rows."""
import argparse
import csv
import io
import json
from math import isclose
from pathlib import Path

HERE = Path(__file__).resolve().parent
SOURCE = "a9c0af3e99b76cb610330be2dde1ba7d5f3ded87"


def table():
    data = json.loads((HERE/SOURCE/"measurements.json").read_text(encoding="utf-8"))
    assert data["input_commit"] == SOURCE and data["run"] == 48690586025
    grids = data["grids"]
    assert sorted(row["h"] for row in grids) == [.00625,.0125,.025]
    stream = io.StringIO()
    writer = csv.writer(stream, lineterminator="\n")
    writer.writerow(["h","write_AB","first_right_A_over_P","first_right_B_over_P",
                     "delta_A_over_P","delta_B_over_P","replay_delta_A_over_P",
                     "replay_delta_B_over_P","decoded_AB"])
    for row in grids:
        times = row["first_ticks_in_P"]
        live, replay = row["tick_shifts_in_P"], row["replay_shifts_in_P"]
        assert row["replay_sham_error"] < 1e-9
        assert set(times) == set(live) == set(replay) == {"00","10","01","11"}
        assert replay["10"][1] == replay["01"][0] == 0
        assert live["10"][1] < 0 and live["01"][0] < 0
        for key in ("00","10","01","11"):
            ta,tb = times[key]
            assert all(isclose(t-t0,dt,abs_tol=2e-15,rel_tol=0)
                       for t,t0,dt in zip(times[key],times["00"],live[key]))
            decoded = str(int(ta > .359)) + str(int(tb < .739))
            assert decoded == key
            writer.writerow([row["h"],key,ta,tb,*live[key],*replay[key],decoded])
    return stream.getvalue()


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--write", action="store_true")
    args = cli.parse_args()
    path = HERE/"first_ticks.csv"
    result = table()
    if args.write:
        path.write_text(result,encoding="utf-8")
    elif result != path.read_text(encoding="utf-8"):
        cli.exit(1, "Published tick table differs.\n")
    else:
        print("OK: four forks on three grids, both replay controls, all twelve decoded pairs.")
