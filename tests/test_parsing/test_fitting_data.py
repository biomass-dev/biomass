import pytest

from biomass.construction.io.fitting_data import (
    FittingData,
    FittingDataPoint,
    read_fitting_data,
)
from biomass.construction.parsing.render import _validate_fitting_data


def _write(tmp_path, text: str, name: str = "data.csv") -> str:
    path = tmp_path / name
    path.write_text(text, encoding="utf-8")
    return str(path)


CSV_4COL = """\
condition,observable,time,value
c1,Total,0,1.0
c1,Total,10,2.5
"""

CSV_5COL = """\
condition,observable,time,value,error
c1,Total,0,1.0,0.1
c1,Total,10,2.5,0.2
"""

CSV_EMPTY_ERROR_COL = """\
condition,observable,time,value,error
c1,Total,0,1.0,
c1,Total,10,2.5,
"""


class TestReadFittingData:
    def test_four_columns(self, tmp_path):
        data = read_fitting_data(_write(tmp_path, CSV_4COL))
        assert data.points == {
            ("Total", "c1"): [
                FittingDataPoint(0.0, 1.0, None),
                FittingDataPoint(10.0, 2.5, None),
            ]
        }
        assert data.observables() == ["Total"]
        assert data.conditions() == ["c1"]

    def test_five_columns_all_errors(self, tmp_path):
        data = read_fitting_data(_write(tmp_path, CSV_5COL))
        points = data.points[("Total", "c1")]
        assert [p.error for p in points] == [0.1, 0.2]

    def test_five_columns_empty_error_column(self, tmp_path):
        # an all-empty error column is equivalent to 4 columns, not an error
        data = read_fitting_data(_write(tmp_path, CSV_EMPTY_ERROR_COL))
        assert all(p.error is None for p in data.points[("Total", "c1")])

    def test_partial_error_column_rejected(self, tmp_path):
        with pytest.raises(ValueError, match=r"mixes rows with and without"):
            read_fitting_data(
                _write(
                    tmp_path,
                    "condition,observable,time,value,error\n"
                    "c1,Total,0,1.0,0.1\n"
                    "c1,Total,10,2.5,\n",
                )
            )

    def test_errors_ok_when_uniform_per_observable(self, tmp_path):
        data = read_fitting_data(
            _write(
                tmp_path,
                "condition,observable,time,value,error\n"
                "c1,WithErr,0,1.0,0.1\n"
                "c1,NoErr,0,2.5,\n",
            )
        )
        assert data.points[("NoErr", "c1")][0].error is None

    def test_header_case_and_whitespace_insensitive(self, tmp_path):
        data = read_fitting_data(
            _write(tmp_path, " Condition , Observable ,Time , Value \nc1, Total , 0 , 1.0\n")
        )
        assert data.points == {("Total", "c1"): [FittingDataPoint(0.0, 1.0, None)]}

    def test_utf8_bom(self, tmp_path):
        path = tmp_path / "data.csv"
        path.write_text(CSV_4COL, encoding="utf-8-sig")
        data = read_fitting_data(str(path))
        assert ("Total", "c1") in data.points

    @pytest.mark.parametrize(
        "bad_header",
        [
            "parameter,value\n",
            "condition,observable,time\n",
        ],
    )
    def test_bad_header(self, tmp_path, bad_header):
        with pytest.raises(ValueError, match="expected columns"):
            read_fitting_data(_write(tmp_path, bad_header))

    def test_long_header(self, tmp_path):
        with pytest.raises(ValueError, match="expected 4 or 5 columns"):
            read_fitting_data(_write(tmp_path, "condition,observable,time,value,error,extra\n"))

    def test_empty_file(self, tmp_path):
        with pytest.raises(ValueError, match="empty"):
            read_fitting_data(_write(tmp_path, ""))

    def test_wrong_row_width(self, tmp_path):
        with pytest.raises(ValueError, match=r"expected 4 columns"):
            read_fitting_data(_write(tmp_path, CSV_4COL + "c1,Total,5\n"))

    def test_row_order_grouped_by_key(self, tmp_path):
        # rows for the same (observable, condition) accumulate in file order
        data = read_fitting_data(
            _write(
                tmp_path,
                "condition,observable,time,value\nc1,Total,0,1\nc2,Total,0,2\nc1,Total,10,3\n",
            )
        )
        assert [p.time for p in data.points[("Total", "c1")]] == [0.0, 10.0]
        assert [p.time for p in data.points[("Total", "c2")]] == [0.0]


class TestValidateFittingData:
    @pytest.fixture
    def model(self, build_model):
        # tspan [0, 50]; condition 'c1'; observable 'Total'
        from .conftest import SYNTHETIC_TEXT

        return build_model(SYNTHETIC_TEXT)

    def _data(self, *points):
        grouped: dict[tuple[str, str], list[FittingDataPoint]] = {}
        for obs, cond, t in points:
            grouped.setdefault((obs, cond), []).append(FittingDataPoint(t, 1.0))
        return FittingData(columns=(), points=grouped)

    def test_valid(self, model):
        _validate_fitting_data(model, self._data(("Total", "c1", 0), ("Total", "c1", 50)))

    def test_unknown_observable(self, model):
        with pytest.raises(ValueError, match="Unknown observable"):
            _validate_fitting_data(model, self._data(("Nope", "c1", 0)))

    def test_unknown_condition(self, model):
        with pytest.raises(ValueError, match="Unknown condition"):
            _validate_fitting_data(model, self._data(("Total", "nope", 0)))

    def test_out_of_tspan(self, model):
        with pytest.raises(ValueError, match="within tspan"):
            _validate_fitting_data(model, self._data(("Total", "c1", 51)))

    def test_non_monotonic(self, model):
        with pytest.raises(ValueError, match="strictly increasing"):
            _validate_fitting_data(model, self._data(("Total", "c1", 10), ("Total", "c1", 5)))

    def test_off_grid_time(self, model):
        with pytest.raises(ValueError, match="simulation grid"):
            _validate_fitting_data(model, self._data(("Total", "c1", 10.5)))

    def test_partial_error_column(self, model):
        data = FittingData(
            columns=(),
            points={
                ("Total", "c1"): [
                    FittingDataPoint(0.0, 1.0, 0.1),
                    FittingDataPoint(10.0, 2.5),
                ]
            },
        )
        with pytest.raises(ValueError, match="mixes rows with and without"):
            _validate_fitting_data(model, data)
