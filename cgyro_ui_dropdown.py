"""Shared native popup presentation; commands and selection remain Tk-managed."""

import tkinter as tk


def install_popup_style(root, style, fonts, palette):
    root._cgyro_popup_theme = (fonts, palette)
    page = palette.get('page', palette['surface'])
    style.configure('ComboboxPopdownFrame', background=page, borderwidth=1,
                    relief='solid', bordercolor=palette['border_subtle'],
                    lightcolor=palette['border_subtle'], darkcolor=palette['border_subtle'])
    for pattern in ('*Menu', '*TCombobox*Listbox'):
        for key, value in dict(background=page, foreground=palette['fg'],
                               font=fonts['body'], borderWidth=0, relief='flat').items():
            root.option_add(pattern + '.' + key, value)
    root.option_add('*Menu.activeBorderWidth', 0)
    # A flat, same-color native menu border is inset spacing, not an outline.
    root.option_add('*Menu.borderWidth', 8)
    root.option_add('*TCombobox*Listbox.selectBorderWidth', 0)

    if getattr(root, '_cgyro_popup_bindings', False):
        return
    root._cgyro_popup_bindings = True

    def on_map(event):
        # Tcl creates combobox listboxes; they need not have Python widget objects.
        widget = str(event.widget)
        fonts, p = root._cgyro_popup_theme
        try:
            kind = root.tk.call('winfo', 'class', widget)
            options = dict(background=p.get('page', p['surface']), foreground=p['fg'],
                           font=fonts['body'], borderwidth=0, relief='flat')
            if kind == 'Menu':
                if root.tk.call(widget, 'cget', '-type') == 'menubar':
                    options['background'] = p['bg']
                else:
                    options['borderwidth'] = 8
                options.update(activebackground=p['surface_hover'], activeforeground=p['fg'],
                               disabledforeground=p['disabled_fg'], activeborderwidth=0)
            else:
                options.update(selectbackground=p['surface_hover'], selectforeground=p['fg'],
                               selectborderwidth=0, highlightthickness=0)
            root.tk.call(widget, 'configure', *[item for key, value in options.items()
                                                for item in ('-' + key, value)])
            if kind == 'Listbox':
                root.tk.call('grid', 'configure', widget, '-padx', 8, '-pady', 8)
                frame = str(root.tk.call('winfo', 'parent', widget))
                popup = str(root.tk.call('winfo', 'parent', frame))
                root.after_idle(lambda: fit_combo(popup))
        except tk.TclError:
            # Native menu implementations may own their colors on some platforms.
            pass

    def fit_combo(popup):
        if not root.tk.call('winfo', 'exists', popup) or not root.tk.call('winfo', 'ismapped', popup):
            return
        trigger = str(root.tk.call('winfo', 'parent', popup))
        width = int(root.tk.call('winfo', 'width', trigger))
        # The toplevel's requested height can still reflect its previous geometry.
        # Size from the listbox plus the 8 px inset and 1 px frame on both sides.
        height = int(root.tk.call('winfo', 'reqheight', popup + '.f.l')) + 18
        screen_width = int(root.tk.call('winfo', 'screenwidth', popup))
        screen_height = int(root.tk.call('winfo', 'screenheight', popup))
        x = min(int(root.tk.call('winfo', 'rootx', trigger)), max(0, screen_width - width))
        top = int(root.tk.call('winfo', 'rooty', trigger))
        y = top + int(root.tk.call('winfo', 'height', trigger))
        if y + height > screen_height:
            y = max(0, top - height)
        root.tk.call('wm', 'geometry', popup, f'{width}x{height}+{x}+{y}')

    root.bind_class('Menu', '<Map>', on_map, add='+')
    root.bind_class('ComboboxListbox', '<Map>', on_map, add='+')


def attach_action_menu(button, menu):
    """Align the native action menu to its trigger without replacing menu bindings."""
    button.configure(menu=menu, direction='below', takefocus=True)

    def fit():
        if not menu.winfo_exists() or not button.winfo_exists() or not menu.winfo_ismapped():
            return
        width = max(button.winfo_width(), menu.winfo_reqwidth())
        height = menu.winfo_reqheight()
        x = min(button.winfo_rootx(), max(0, menu.winfo_screenwidth() - width))
        y = button.winfo_rooty() + button.winfo_height()
        if y + height > menu.winfo_screenheight():
            y = max(0, button.winfo_rooty() - height)
        try:
            menu.tk.call('wm', 'geometry', str(menu), f'{width}x{height}+{x}+{y}')
        except tk.TclError:
            pass  # Keep OS-managed positioning where menu windows are not exposed.

    menu.bind('<Map>', lambda _event: button.after_idle(fit), add='+')
