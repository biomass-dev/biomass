import os

import pytest

from biomass import Text2Model
from biomass.construction.matching.reaction_rules import DetectionError


@pytest.mark.parametrize("typo", ["typo_1", "typo_2"])
def test_typo_detection(sandbox, typo):
    t2m = Text2Model(sandbox(f"{typo}.txt"))
    with pytest.raises(DetectionError) as e:
        t2m.convert()
    assert "Maybe: 'binds'." in str(e.value)
    assert not os.path.isdir(typo)


def test_unregistered_rule(sandbox):
    t2m = Text2Model(sandbox("unregistered_rule.txt"))
    with pytest.raises(DetectionError) as e:
        t2m.convert()
    assert "Unregistered words in line1: A ubiquitinates B --> uB" in str(e.value)
    assert not os.path.isdir("unregistered_rule")
