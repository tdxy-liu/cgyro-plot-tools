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
| Hairlines | `#e9e7e4` |
| Links | `#2eaadc` |
| Errors | `#eb5757` |
| Help text surface / popovers | `#ffffff` |

Secondary and disabled text use 72% ink over paper; placeholders use the reference's
60% ink. Primary actions use bold text and a subtle grey surface instead of a large
solid blue area. The explicit dark theme remains available for compatibility.
Its Radix palette and MIT license are retained in `cgyro_ui_palette.py` and
`third_party/radix-colors-LICENSE.txt`.

## Native components

- Ghost buttons have no normal-state border or fill. Hover and pressed states only
  change the surface color. Rounded surfaces use a maximum 4-device-pixel corner.
- Inline entries retain native Tk selection, editing, clipboard and keyboard
  behavior. Only the focused field receives a one-pixel hairline bottom rule.
- Dropdown arrows, enabled/disabled actions, checked controls and keyboard focus
  remain visible. No extra instructional text or decorative graphics are added.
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
