"""Paper-style UI tokens and native ttk surfaces; never used by plot renderers."""

import tkinter as tk


PAPER = {
    "ink": "#37352f", "paper": "#f7f6f3", "page": "#ffffff",
    "hover": "#efedea", "pressed": "#e3e1db", "hairline": "#e9e7e4",
    "link": "#2eaadc", "error": "#eb5757",
}


def blend(foreground, background, opacity):
    channels = [round(int(foreground[i:i + 2], 16) * opacity +
                      int(background[i:i + 2], 16) * (1 - opacity)) for i in (1, 3, 5)]
    return '#' + ''.join(f'{value:02x}' for value in channels)


def paper_palette():
    ink, bg = PAPER['ink'], PAPER['paper']
    muted = blend(ink, bg, .72)
    return dict(bg=bg, surface=bg, surface_alt=PAPER['hover'], surface_hover=PAPER['hover'],
                surface_active=PAPER['pressed'], page=PAPER['page'], fg=ink, fg_secondary=ink,
                muted=muted, placeholder=blend(ink, bg, .6), border=PAPER['hairline'],
                border_subtle=PAPER['hairline'], border_strong=PAPER['hairline'],
                accent=PAPER['link'], accent_hover=PAPER['link'], accent_pressed=PAPER['link'],
                accent_dark=PAPER['link'], accent_soft=PAPER['hover'],
                select_bg=PAPER['hover'], select_fg=ink,
                tree_select_bg=PAPER['hover'], tree_select_fg=ink,
                disabled_bg=bg, disabled_fg=muted, trough=bg,
                scroll_thumb=PAPER['hairline'], scroll_hover=PAPER['pressed'], scroll_pressed=muted,
                disclosure_bg=bg, disclosure_hover=PAPER['hover'],
                code_bg=PAPER['hover'], code_fg=ink,
                warning_bg=PAPER['hover'], warning_fg=ink, error=PAPER['error'],
                on_accent=PAPER['page'])


def install_surfaces(root, style, palette):
    """Use nine-slice Tk images for 4 px corners and a focus-only input bottom rule.

    Widgets, keyboard handling and sizing remain native ttk. Images are owned by the
    Tcl interpreter and repainted on theme changes; no event animation or plot state.
    """
    if not hasattr(root, '_cgyro_paper_images'):
        root._cgyro_paper_images = {}
        root._cgyro_native_layouts = {name: style.layout(name) for name in
                                     ('TButton', 'TMenubutton', 'TEntry', 'TCombobox',
                                      'TSpinbox', 'TNotebook.Tab')}
    images = root._cgyro_paper_images

    def surface(name, color, *, field=False, focused=False):
        width, height = (9, 3) if field else (12, 12)
        if name not in images:
            images[name] = tk.PhotoImage(master=root, width=width, height=height)
        photo = images[name]
        photo.blank()
        for y in range(height):
            edge = 0 if field else (3, 1, 1, 0)[min(y, height - y - 1, 3)]
            photo.put(color, to=(edge, y, width - edge, y + 1))
        if field and focused:
            photo.put(palette['border'], to=(0, height - 1, width, height))
        return photo

    for kind, normal, selected in (
            ('Ghost', palette['bg'], palette['surface_hover']),
            ('Primary', palette['surface_alt'], palette['surface_hover']),
            ('Tab', palette['bg'], palette['surface_hover']),
            ('Field', palette['bg'], palette['bg'])):
        field = kind == 'Field'
        normal_image = surface(kind + '.normal', normal, field=field)
        hover_image = surface(kind + '.hover', selected, field=field)
        active_image = surface(kind + '.pressed', palette['bg'] if field else palette['surface_active'], field=field)
        focus_image = surface(kind + '.focus', selected, field=field, focused=field)
        disabled_image = surface(kind + '.disabled', palette['disabled_bg'], field=field)
        element = 'Paper.' + kind
        if element not in style.element_names():
            states = [('disabled', disabled_image)]
            if field:
                states.append(('focus', focus_image))
            else:
                states.extend([('pressed', active_image), ('selected', hover_image),
                               ('active', hover_image), ('focus', focus_image)])
            style.element_create(element, 'image', normal_image, *states,
                                 border=(0, 0, 0, 1) if field else 4, padding=0, sticky='nswe')

    def replace(layout, substitutions):
        result = []
        for name, options in layout:
            options = dict(options)
            if name in substitutions:
                # Native border elements may paint after their children. Our image
                # fills the surface, so draw it first or it covers button labels.
                options.pop('border', None)
            if 'children' in options:
                options['children'] = replace(options['children'], substitutions)
            result.append((substitutions.get(name, name), options))
        return result

    for name, substitutions in (
            ('TButton', {'Button.border': 'Paper.Ghost'}),
            ('TMenubutton', {'Menubutton.border': 'Paper.Ghost'}),
            ('TEntry', {'Entry.field': 'Paper.Field'}),
            ('TCombobox', {'Combobox.field': 'Paper.Field'}),
            ('TSpinbox', {'Spinbox.field': 'Paper.Field'}),
            ('TNotebook.Tab', {'Notebook.tab': 'Paper.Tab'})):
        style.layout(name, replace(root._cgyro_native_layouts[name], substitutions))
    style.layout('Accent.TButton', replace(root._cgyro_native_layouts['TButton'],
                                           {'Button.border': 'Paper.Primary'}))
