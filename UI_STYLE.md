# Desktop UI

This specification applies to Comparison and Transfer Explorer controls only. Plotting defaults, scientific colormaps, normalization, grids, mathematical notation and exported figures are owned by the plotting modules and are not themed.

## Color

Offline sRGB values in `cgyro_ui_palette.py` come from [Radix Colors](https://github.com/radix-ui/colors). The MIT license is included in `third_party/radix-colors-LICENSE.txt`.

Use the [Radix scale roles](https://www.radix-ui.com/colors/docs/palette-composition/understanding-the-scale): Slate 1–2 for backgrounds, 3–5 for normal/hover/selected controls, 6–8 for boundaries, 11–12 for text. Blue 9–10 identifies the primary action; Blue 3/5/11/12 identifies selection without giving every group an accent color. Amber is reserved for warning/search highlights and Red for errors. Disabled text remains readable.

## Type and layout

- Use three sizes, 9/10/12 pt at standard desktop scaling, with a 12-device-pixel minimum at lower Tk scaling. Use weight and spacing for other hierarchy; help headings use these same sizes.
- Align labels to a shared 32% column within forms. Narrow forms switch whole label/control pairs to stacked rows.
- Groups use headings and whitespace, without enclosing borders, rounding, colored side rails or shadows. Controls remain rectangular.
- Tk/ttk rasterizes outlines to whole device pixels. It cannot draw a true 0.5 px native border. Use borderless groups/buttons and the minimum one-pixel outline for inputs and focus indicators.
- No transition animations. Tooltip delay is a hover/focus dwell, not a visual transition.

## Copy and behavior

- Do not use middle dots as separators. Units use parentheses.
- Keep field help in optional hover/focus tooltips or existing help pages. Do not repeat the workflow in permanent instructional labels.
- Use concise scientific labels. Translation and English display aliases must never replace stored option tokens.
- Preserve all controls, parameter defaults and callbacks. Neither appearance changes nor language changes should redraw scientific results or reload case data.

## v0.3.1 verification

- Linux Python 3.10: 164 tests, no failures (three optional updated-GACODE integration checks skipped). Coverage includes real Tk layouts, DPI scaling, language changes, FULLT rendering, compressed data and exports.
- Windows Python 3.12: UI/scientific regressions passed; three Git tests failed at repository initialization during the combined suite. All 16 update-proxy tests passed in isolation; the combined-run discrepancy remains environment-specific.
- Real Xft Tk screenshots checked for Chinese/English, light/dark modes, Comparison/Transfer Explorer, 1280×900 and 920×680 windows. Old Conda core-X11 Tk screenshots were rejected due to escaped Chinese glyphs; final checks use the functioning Xft runtime.
- Existing defaults, option initialization, serialization and restore functions were compared against the previous commit; plotting/reader/export implementation files are unchanged.
