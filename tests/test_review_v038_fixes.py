"""Regression tests for cgyro-plot-tools v0.3.8 GUI layout & version fallback fixes.

Runs cleanly both with Tk installed and in headless CI containers without python3-tk.
"""
import ast
import importlib.util
from pathlib import Path
import sys
import types
import unittest

REPO_ROOT = Path(__file__).resolve().parent.parent


def _ensure_tkinter_stub():
    if 'tkinter' in sys.modules:
        return
    try:
        import tkinter  # noqa: F401
    except ModuleNotFoundError:
        tk_mod = types.ModuleType('tkinter')
        tk_mod.TclError = RuntimeError
        tk_mod.Canvas = type('Canvas', (), {})
        tk_mod.Toplevel = type('Toplevel', (), {})
        font_mod = types.ModuleType('tkinter.font')
        font_mod.Font = type('Font', (), {})
        ttk_mod = types.ModuleType('tkinter.ttk')
        ttk_mod.Frame = type('Frame', (), {})
        ttk_mod.Style = type('Style', (), {})
        tk_mod.font = font_mod
        tk_mod.ttk = ttk_mod
        sys.modules['tkinter'] = tk_mod
        sys.modules['tkinter.font'] = font_mod
        sys.modules['tkinter.ttk'] = ttk_mod


def _load_module(name, path):
    _ensure_tkinter_stub()
    spec = importlib.util.spec_from_file_location(name, str(path))
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod
    spec.loader.exec_module(mod)
    return mod


class TestDropdownPositioning(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.dropdown = _load_module('cgyro_ui_dropdown', REPO_ROOT / 'cgyro_ui_dropdown.py')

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
        _ensure_tkinter_stub()
        for mod_name, attrs in (
            ('cgyro_ui_language', {'get_language': lambda _r: types.SimpleNamespace(pair=lambda zh, en: zh)}),
            ('cgyro_fonts', {'gui_font_family': lambda _r: ('DejaVu Sans', True), 'configure_plot_fonts': lambda: None}),
            ('cgyro_ui_paper', {'paper_palette': lambda: {'bg': '#fff', 'surface': '#f9f9f9', 'fg': '#111', 'border': '#ccc'}, 'install_surfaces': lambda *a: None}),
            ('cgyro_ui_palette', {'RADIX': {'dark': {'slate': ['#111'] * 12, 'blue': ['#11f'] * 12, 'amber': ['#fa0'] * 12, 'red': ['#f00'] * 12}}}),
        ):
            m = types.ModuleType(mod_name)
            for k, v in attrs.items():
                setattr(m, k, v)
            sys.modules[mod_name] = m
        _load_module('cgyro_ui_dropdown', REPO_ROOT / 'cgyro_ui_dropdown.py')
        cls.common = _load_module('cgyro_ui_common', REPO_ROOT / 'cgyro_ui_common.py')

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
        version_text = (REPO_ROOT / 'VERSION').read_text(encoding='utf-8').strip()
        update_src = (REPO_ROOT / 'cgyro_update.py').read_text(encoding='utf-8')
        self.assertIn(f'DEFAULT_VERSION = "{version_text}"', update_src)

    def test_syntax_of_updated_ui_modules(self):
        for name in ('cgyro_ui_dropdown.py', 'cgyro_ui_common.py'):
            ast.parse((REPO_ROOT / name).read_text(encoding='utf-8'))


if __name__ == '__main__':
    unittest.main()
