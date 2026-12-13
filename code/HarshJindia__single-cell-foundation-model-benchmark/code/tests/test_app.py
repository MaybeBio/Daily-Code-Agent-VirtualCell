import unittest
from streamlit.testing.v1 import AppTest


class DashboardTests(unittest.TestCase):
    def test_all_views(self):
        app = AppTest.from_file("app.py").run(timeout=30)
        self.assertFalse(app.exception)
        for view in ["Model comparison", "Donor-level results", "Computational efficiency"]:
            app.sidebar.radio[0].set_value(view).run(timeout=30)
            self.assertFalse(app.exception)

    def test_no_selected_models(self):
        app = AppTest.from_file("app.py").run(timeout=30)
        app.sidebar.radio[0].set_value("Model comparison").run(timeout=30)
        app.multiselect[0].set_value([]).run(timeout=30)
        self.assertFalse(app.exception)
        self.assertEqual(len(app.warning), 1)


if __name__ == "__main__":
    unittest.main()
