"""Shared native popup presentation; commands and selection remain Tk-managed.

Fixes (v0.3.8 review):
- Clamp popup geometry against virtual screen bounds (vrootx/vrooty/vrootwidth/
  vrootheight) so multi-monitor setups with negative or extended coordinates do
  not snap menus back onto the primary monitor.
- Call update_idletasks() before measuring requested dimensions and fall back
  safely when screen height above and below the trigger is constrained.
- Guard attach_action_menu against duplicate <Map> bindings on the same menu.
"""

import tkinter as tk


def compute_popup_position(
    btn_x, btn_y, btn_h, menu_w, menu_h,
    screen_w, screen_h, vroot_x=0, vroot_y=0,
):
    """Compute clamped (x, y) popup coordinates respecting multi-monitor bounds."""
    min_x = vroot_x
    max_x = max(min_x, vroot_x + screen_w - menu_w)
    x = min(max(btn_x, min_x), max_x)

    below_y = btn_y + btn_h
    min_y = vroot_y
    max_y = max(min_y, vroot_y + screen_h - menu_h)
    if below_y + menu_h <= vroot_y + screen_h:
        y = below_y
    elif btn_y - menu_h >= min_y:
        y = btn_y - menu_h
    else:
        y = min(max(below_y, min_y), max_y)
    return int(x), int(y)


def install_popup_style(root, style, fonts, palette):
    root._cgyro_popup_theme = (fonts, palette)
    page = palette.get('page', palette['surface'])
    for key, value in dict(background=page, foreground=palette['fg'],
                           font=fonts['body'], borderWidth=0, relief='flat').items():
        root.option_add('*Menu.' + key, value)
    root.option_add('*Menu.activeBorderWidth', 0)
    # A flat, same-color native menu border is inset spacing, not an outline.
    root.option_add('*Menu.borderWidth', 8)

    if getattr(root, '_cgyro_popup_bindings', False):
        return
    root._cgyro_popup_bindings = True

    def on_map(event):
        widget = str(event.widget)
        fonts, p = root._cgyro_popup_theme
        try:
            options = dict(background=p.get('page', p['surface']), foreground=p['fg'],
                           font=fonts['body'], borderwidth=0, relief='flat')
            if root.tk.call(widget, 'cget', '-type') == 'menubar':
                options['background'] = p['bg']
            else:
                options['borderwidth'] = 8
            options.update(activebackground=p['surface_hover'], activeforeground=p['fg'],
                           disabledforeground=p['disabled_fg'], activeborderwidth=0)
            root.tk.call(widget, 'configure', *[item for key, value in options.items()
                                                for item in ('-' + key, value)])
        except tk.TclError:
            # Native menu implementations may own their colors on some platforms.
            pass

    root.bind_class('Menu', '<Map>', on_map, add='+')


def attach_action_menu(button, menu):
    """Align the native action menu to its trigger without replacing menu bindings."""
    button.configure(menu=menu, direction='below', takefocus=True)
    if getattr(menu, '_cgyro_action_trigger', None) is button:
        return
    menu._cgyro_action_trigger = button

    def fit():
        if not menu.winfo_exists() or not button.winfo_exists() or not menu.winfo_ismapped():
            return
        menu.update_idletasks()
        # Keep Tk's natural menu width so its item hit areas and hover fill the
        # whole popup. Resizing only the window leaves empty, unclickable space.
        width = max(1, menu.winfo_reqwidth())
        height = max(1, menu.winfo_reqheight())
        vroot_x = menu.winfo_vrootx()
        vroot_y = menu.winfo_vrooty()
        screen_w = max(menu.winfo_vrootwidth(), menu.winfo_screenwidth())
        screen_h = max(menu.winfo_vrootheight(), menu.winfo_screenheight())
        x, y = compute_popup_position(
            button.winfo_rootx(), button.winfo_rooty(), button.winfo_height(),
            width, height, screen_w, screen_h, vroot_x=vroot_x, vroot_y=vroot_y,
        )
        try:
            menu.tk.call('wm', 'geometry', str(menu), f'{width}x{height}+{x}+{y}')
        except tk.TclError:
            pass  # Keep OS-managed positioning where menu windows are not exposed.

    menu.bind('<Map>', lambda _event: button.after_idle(fit), add='+')
