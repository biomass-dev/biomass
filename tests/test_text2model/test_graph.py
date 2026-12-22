import os

from biomass import Text2Model

file_dir = os.path.join(os.path.dirname(__file__), "text_files")
txt_files = [name for name in os.listdir(file_dir) if name.endswith(".txt") and "__" not in name]

skipped_files = ["duplicate_binding.txt", "typo_1.txt", "typo_2.txt", "unregistered_rule.txt"]


def test_graph(sandbox, tmp_path):
    for model_file in txt_files:
        if model_file in skipped_files:
            continue
        name = model_file.split(".")[0]
        model = Text2Model(sandbox(model_file))
        model.register_word({"dissociate": ["releases"]})
        model.convert()
        model.static_plot(save_dir=str(tmp_path), file_name=f"{name}.png")
        model.dynamic_plot(save_dir=str(tmp_path), file_name=f"{name}.html", show=False)
        assert os.path.getsize(os.path.join(str(tmp_path), f"{name}.png")) > 1024 * 10
        assert os.path.getsize(os.path.join(str(tmp_path), f"{name}.html")) > 1024 * 2
