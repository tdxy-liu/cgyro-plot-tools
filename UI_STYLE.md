# Desktop UI

The default light theme follows the user-supplied `design.md` Notion-style reference.
It applies to Comparison and Transfer Explorer controls only. Scientific colors,
fonts, grids, limits, defaults, normalization and export settings belong to the plot
renderers and are unchanged by this theme.

## Paper palette

`cgyro_ui_paper.py` holds the offline design tokens:

| Role | Color |
| --- | --- |
| Paper canvas | `#f7f6f3` |
| Text and focus indicators | `#37352f` |
| Hover / selected rows | `#efedea` |
| Pressed controls | `#e3e1db` |
| Section hairlines | `#e9e7e4` |
| Control borders | 20% ink over paper |
| Focused control borders | 45% ink over paper |
| Enabled checkbox marks | 85% ink over control surface |
| Links | `#2eaadc` |
| Errors | `#eb5757` |
| Help text surface / popovers | `#ffffff` |

Secondary and disabled text use 72% ink over paper; placeholders use the reference's
60% ink. Primary actions use bold text and a subtle grey surface instead of a large
solid blue area. The explicit dark theme remains available for compatibility.
Its Radix palette and MIT license are retained in `cgyro_ui_palette.py` and
`third_party/radix-colors-LICENSE.txt`.

## Native components

- Inputs, dropdowns, spinboxes and action buttons have a persistent thin outline.
  Focus strengthens the outline; hover only changes the surface color.
  Disclosure headings remain unboxed.
  Native Tk uses a softened one-device-pixel hairline and near-square corners.
- Entries retain native Tk selection, editing, clipboard and keyboard behavior.
  Focus strengthens the complete border, without moving or resizing the field.
- Checkboxes use a drawn tick, not Clam's platform-dependent X. Empty, selected,
  mixed and disabled states remain distinct. Indicators follow UI DPI scaling and
  do not depend on an installed symbol font. Native click and Space bindings remain.
- Dropdown arrows, enabled/disabled actions, checked controls and keyboard focus
  remain visible. No extra instructional text or decorative graphics are added.
- Action menus and value selectors share a light, DPI-scaled chevron, a complete
  outer outline, and a white popup with 8 px inset and soft grey highlighted rows.
  Popup menus align to their trigger and are at least its width on X11. Native
  operating-system menus retain platform positioning when Tk cannot expose it.
  Command menus keep actions; value selectors retain their exact stored tokens.
- Tk image elements are nine-sliced native surfaces, held by their Tcl interpreter.
  No new runtime dependencies or startup downloads are needed.
- No transitions, floating effects, gradients, shadows or decorative drag handles.
  Existing pane resizing remains functional; controls do not gain fake drag behavior.

## Type and layout

- Three UI sizes: 12, 14 and 16 logical pixels at 96 DPI, scaled with Tk's DPI and
  never smaller than 12 device pixels. Larger document display headings are omitted
  from the compact scientific controls.
- Use the installed host sans on Windows/macOS. Linux retains the bundled Noto
  Sans CJK SC family to keep Chinese and Latin text reliable. No plotting font changes.
- Native Tk provides normal/bold weights; these implement the reference's hierarchy
  without requiring additional font faces. Code snippets retain their fixed-width font.
- Main spacing uses the 4 px base, with 8 px internal gaps and 12/16/24 px group spacing.
- Keep the existing resizable parameter/results panes. The reference's 708 px article
  column and 48 px section gaps do not constrain scientific figures or the compact sidebar.
- Forms share a 32% label column; narrow forms stack whole label/control pairs.
  Default remains content-sized and moves below the log toggles when the row cannot fit.
- Preserve all option tokens, defaults, callbacks, saved sessions and computation.
  Do not use middle dots as UI separators or restore redundant permanent explanations.

## v0.3.3 verification

- Linux Python 3.10 / Tk 8.6.12: 165 tests, no failures; three optional updated-GACODE
  integration checks skipped. Real Xft screenshots checked both tools, Chinese/English,
  light/dark themes and 1280x900 / 920x680 windows. Focused input rendering was inspected.
- Windows Python 3.12: all 18 Tk workflow/layout tests passed, including multiple DPI
  settings and language changes. macOS and native Windows screenshots were not verified.
- Parameter initializers and settings serialization were compared with v0.3.2.
  Scientific plotting, readers, transfer algorithms and plotting font modules are unchanged.

## v0.3.4 verification

- All 18 existing GUI workflow/layout tests passed on both Linux and Windows.
- Actual Linux Tk checks covered mouse/Space toggling, disabled and mixed states,
  theme changes, and indicator scaling at 96/192 DPI. Both tools were visually
  checked in Chinese/English, light/dark, and normal/narrow windows.
- Only the shared presentation helpers changed; parameter definitions, plotting
  modules, calculations and exports are unchanged. macOS was not tested.

## v0.3.5 verification

- Color-only adjustment verified in actual Linux Tk windows at 96/192 DPI, including
  mouse/Space toggling, disabled and mixed indicators, and theme switching.
- Geometry, text, option values and scientific modules are unchanged.

## v0.3.6 design review

The supplied design.md was read again, together with the user's later requests for
visible borders and reduced opacity. Those later requests override borderless
buttons/inputs in the reference. Keep the scientific two-pane layout and three
compact UI sizes; do not impose an article-width limit on plots.

- Corrected inconsistent solid/boxed dropdown arrows, narrow command popups,
  popup surface colors and inset spacing, and hover border changes.
- Kept the 20% normal border, 45% focus border and 85% checkbox mark; no new text,
  animation, shadow, drag handle, scientific parameter or plotting style.
- Native command menus and comboboxes remain separate controls because they perform
  different operations, while using the same presentation tokens.
- Linux and Windows each passed 20 GUI workflow/layout tests. Actual Linux popup
  screenshots were inspected at 96/192 DPI; both tools were checked in light/dark,
  Chinese/English and normal/narrow windows. Escape, keyboard selection, disabled
  selectors and model preservation passed. Windows command-menu wiring was tested
  without posting its OS-modal menu; its open-menu visuals and macOS were not verified.

## v0.3.7 menu selectors

- Every nonlinear value selector now uses the same native `ttk.Menubutton` and
  `tk.Menu` as More, including Transfer Explorer settings and result selection.
  Button surface, centered text, chevron, popup colors and row spacing are shared.
- Popups align with the trigger and use their natural content width. The whole
  row remains clickable and highlighted, without stretching unused popup space.
- Keep canonical value tokens, defaults, dynamic choices, language switching,
  selection callbacks and saved settings. Space/Down/Enter/F4 open the selector;
  arrows/Enter select, Escape cancels and restores focus. Empty and disabled
  selectors do not open. No extra explanatory copy or animation was added.
- Linux and Windows each passed 21 GUI workflow/layout tests. Linux popup
  screenshots and mouse/keyboard behavior were checked; both tools were inspected
  in Chinese/English, light/dark and normal/narrow layouts. Windows native menu
  command wiring was checked without entering the OS-modal popup loop; native
  Windows open-menu visuals and macOS were not verified.
- Parameter defaults, serialization, calculations and scientific plotting remain
  unchanged. This supersedes the separate-control approach in v0.3.6.
