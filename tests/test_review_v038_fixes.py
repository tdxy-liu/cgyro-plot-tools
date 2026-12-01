"""Display-independent checks for the GUI review fixes, using real modules."""
import importlib
from pathlib import Path
import types
import unittest

REPO_ROOT = Path(__file__).resolve().parent.parent


class TestDropdownPositioning(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.dropdown = importlib.import_module('cgyro_ui_dropdown')

    def test_multi_monitor_negative_x_not_snapped_to_primary(self):
        x, y = self.dropdown.compute_popup_position(
            btn_x=-800, btn_y=120, btn_h=28, menu_w=180, menu_h=120,
            screen_w=3840, screen_h=1080, vroot_x=-1920, vroot_y=0,
        )
        self.assertEqual(x, -800)
        self.assertEqual(y, 148)

    def test_bottom_edge_flips_above_trigger(self):
        x, y = self.dropdown.compute_popup_position(
            btn_x=200, btn_y=980, btn_h=28, menu_w=160, menu_h=200,
            screen_w=1920, screen_h=1080, vroot_x=0, vroot_y=0,
        )
        self.assertEqual(x, 200)
        self.assertEqual(y, 780)

    def test_right_edge_clamped_within_virtual_screen(self):
        x, y = self.dropdown.compute_popup_position(
            btn_x=1850, btn_y=100, btn_h=28, menu_w=200, menu_h=100,
            screen_w=1920, screen_h=1080, vroot_x=0, vroot_y=0,
        )
        self.assertEqual(x, 1720)
        self.assertEqual(y, 128)


class TestCommonLayoutAndVersionSync(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.common = importlib.import_module('cgyro_ui_common')

    def test_wheel_steps_windows_and_linux_and_macos(self):
        self.assertEqual(self.common._wheel_steps(types.SimpleNamespace(num=4)), -2)
        self.assertEqual(self.common._wheel_steps(types.SimpleNamespace(num=5)), 2)
        self.assertEqual(self.common._wheel_steps(types.SimpleNamespace(delta=120)), -2)
        self.assertEqual(self.common._wheel_steps(types.SimpleNamespace(delta=-120)), 2)
        self.assertEqual(self.common._wheel_steps(types.SimpleNamespace(delta=1)), -1)
        self.assertEqual(self.common._wheel_steps(types.SimpleNamespace(delta=-1)), 1)

    def test_form_layout_preserves_language_switch_text(self):
        fake_widget = types.SimpleNamespace(
            _text='旧中文标签',
            cget=lambda key: fake_widget._text,
        )
        form = object.__new__(self.common.FormLayout)
        self.assertEqual(form._resolve_source_text(fake_widget), '旧中文标签')
        fake_widget._form_last_wrapped = '旧中文\n标签'
        fake_widget._text = '旧中文\n标签'
        self.assertEqual(form._resolve_source_text(fake_widget), '旧中文标签')
        fake_widget._text = 'New English Label'
        self.assertEqual(form._resolve_source_text(fake_widget), 'New English Label')

    def test_enforce_paned_minimums_clamps_sash(self):
        sash = [200]
        fake_pane = types.SimpleNamespace(
            winfo_exists=lambda: True,
            winfo_width=lambda: 920,
            panes=lambda: ('left', 'right'),
            sashpos=lambda idx, val=None: sash[0] if val is None else sash.__setitem__(0, val),
        )
        self.common.enforce_paned_minimums(fake_pane, left_min=320, right_min=380)
        self.assertEqual(sash[0], 320)
        sash[0] = 700
        self.common.enforce_paned_minimums(fake_pane, left_min=320, right_min=380)
        self.assertEqual(sash[0], 540)

    def test_default_version_matches_version_file(self):
        from cgyro_update import DEFAULT_VERSION
        version_text = (REPO_ROOT / 'VERSION').read_text(encoding='utf-8').strip()
        self.assertEqual(DEFAULT_VERSION, version_text)

    def test_gui_entry_points_and_help_remain_importable(self):
        from cgyro_comparison import CGYRO_Comparison
        from cgyro_fullt_trace_ui import FullTTraceApp
        from cgyro_ui_common import show_interface_guide
        from cgyro_ui_language import LocalizedCombobox
        for entry in (CGYRO_Comparison, FullTTraceApp, show_interface_guide, LocalizedCombobox):
            self.assertTrue(callable(entry))


if __name__ == '__main__':
    unittest.main()
