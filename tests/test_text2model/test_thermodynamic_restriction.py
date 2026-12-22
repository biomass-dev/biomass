from biomass import Text2Model


def test_text2model(sandbox):
    abc = Text2Model(sandbox("abc.txt"))
    abc.convert()
    # test thermodynamic restrictions
    desired = [["1", "2", "3", "4"]]
    actual = abc.restrictions
    assert len(actual) == 1
    assert set(desired[0]) == set(actual[0])
