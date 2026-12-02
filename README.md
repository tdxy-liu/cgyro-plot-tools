# CGYRO Comparison Tool

这是一个基于 Python 的图形用户界面 (GUI) 工具，用于比较和可视化 CGYRO 模拟结果。它允许用户加载多个模拟案例，并绘制各种物理量随 $k_y$ 或时间的演化图，以及 2D 涨落动画。

本仓库维护 CGYRO 非线性绘图工具及其 FULLT 转移分析功能，入口分别为 `cgyro_comparison.py` 和 `cgyro_fullt_trace.py`。仓库包含绘图、数据读取与导出、界面、更新组件，以及相应的文档、测试和依赖许可证。实验平衡／剖面数据、集群作业提交脚本和独立研究脚本不随工具分发；算例数据从用户选择的目录读取。

## 功能特性

### 最新更新

- **v0.3.11 算例选择锁定修复**：未勾选“锁定选择”时，切换绘图下拉选项会清除算例选区；勾选后保留。取消下拉选择、绘图操作及程序内部刷新不清除选区，绘图参数和计算模块保持不变。
- **v0.3.10 导出文件与更新兼容**：将默认 `FULLT_exports` 输出目录加入 Git 忽略规则，保留本地导出的图和数据，避免它们阻止程序更新。源码改动仍由更新器检查并保护。
- **v0.3.9 界面修订**：合并菜单定位、表单重排、提示框、滚动隔离与分栏修复，补齐主界面对应调整；恢复界面说明入口，修正菜单主题参数并隔离回归测试。绘图参数、数据处理和科学计算保持不变。
- **v0.3.8 仓库整理**：移除与绘图工具运行无关的实验输入数据、集群作业提交脚本及其测试、旧的独立能量追踪脚本，并补充忽略规则。主工具和 FULLT 转移分析的绘图功能、参数及计算保持不变。
- **v0.2.42 FULLT 弱结构显示与模式标记**。两套工具的新图默认使用零点对称的 asinh 色标，让较弱的正负转移更容易辨认。色标上限覆盖原始峰值，可切回线性映射。黑色菱形按所在谱网格的大小绘制，放大局部时菱形和白边一起放大。
- **v0.2.41 恢复 FULLT 谱点网格**。主工具在每个实际的 $k_x'$、$k_y'$ 位置画细点线，零轴用实线。转移追踪面板恢复原来的浅色主刻度网格。色标旁的科学计数倍数与色标刻度数字同字号。
- **v0.2.40 网格可见性与色阶增强**：修复主工具最终样式处理把 FULLT 网格放到色块下方的问题，两套工具统一采用清晰的细灰色主网格线。红—白—蓝色标加密到 2048 级，收窄近零白色过渡并增强中等幅值颜色。
- **v0.2.39 FULLT 色标与中等渐变**：两套工具统一采用零点居中、正负对称的色标，自动范围由最大绝对值确定，归一化时正负值共用一个除数。主工具新增 `Color max`，可与追踪工具填写相同上限。统一刻度和科学计数格式，平滑色块采用 20% 实色核心及渐退边缘，网格线同步淡化。
- **v0.2.38 折叠箭头与 FULLT 标注**：折叠区收起时箭头向右，展开时向下。主工具和转移追踪工具的 FULLT 图统一用 $T$ 表示转移量，保留波数和归一化标注。
- **v0.2.37 时间输入随模式切换**：手动模式显示起止时间，末段比例模式只显示百分比，末段时长模式只显示时长，完整区间模式隐藏时间输入框并收回空白。侧边栏与 Plot 菜单切换模式均保留之前输入的值，切回手动时恢复原来的起止时间。
- **v0.2.36 紧凑侧边栏**：两套 GUI 默认字号由 11 pt 调整为 10 pt，次要说明为 9 pt，并收紧控件留白。移除侧边栏顶部重复的软件标题和版本信息，主窗口标题栏显示软件名与版本号；算例统计集中在底部状态栏，为诊断和时间设置留出更多空间。
- **v0.2.35 频率绘图与字体修复**：修复快速加载算例后 Frequency/Growth Rate 无曲线的问题；按需读取频率文件，缺失或尺寸异常时显示算例及原因。移除两套 GUI 中的操作步骤编号。旧式 X11 Tk 可使用程序私有的 Xft 运行库，使附带的 Noto Sans CJK SC 11 pt 真正生效，无需替换共享 Conda。
- **v0.2.34 中文切换修复与界面精简**：选择中文后立即翻译界面，字体检测不再覆盖语言选择；兼容旧式 X11 Tk 的小写字体名及 `song ti` / `fangsong ti` 中文字体回退。两套 GUI 移除 Choose preset / Save preset，继续通过工作区与会话保存算例和参数。
- **v0.2.33 更新检测与兼容修复**：主分支 `VERSION` 读取失败时改用 GitHub API；只有旧 Release 可访问时明确报告无法确认更新，不再误报“已是最新版”。修复 Python 3.9 的 Tk 字体初始化兼容问题，并兼容新版 Matplotlib 的字体测试。
- **v0.2.32 GUI 与语言设置**：两套界面统一字体、间距和可伸缩表单，按选择算例、设置诊断/追踪、时间与样式、运行、结果组织；公式说明默认折叠。新增 **Settings → Language / 设置 → 语言**，即时切换中英文并保存偏好；内部参数、已选算例和绘图结果保持原样。独立追踪工具更名为 **CGYRO Transfer Explorer / CGYRO 转移分析**，启动命令仍为 `python cgyro_fullt_trace.py`。见 [新版界面说明](GUI_GUIDE.md)。
- **v0.2.31 色标标注位置**：FULLT 追踪图的科学计数倍数（如 `×10⁻³`）移到色标右侧上方，与第一张图的 kx/ky 标注分开；预览与导出使用相同位置规则。
- **v0.2.30 FULLT 渐变优化**：所有追踪面板统一采用中心更实、边缘淡出区更窄的平滑渲染；进一步减弱网格和零轴线。保留原有红—白—蓝配色、面板倍数及共享色标范围，原始数据和追踪路径不变。
- **v0.2.29 面板倍数修复**：输入或粘贴倍数会自动切到 Custom；共享色标默认按未放大数据确定，修改第三张的倍数不会再扩大色标、冲淡前两张。预览状态栏显示实际倍数和色标范围，超范围的颜色饱和情况写入导出元数据。
- **v0.2.28 FULLT 出图样式与面板放大**：追踪图恢复经典红—白—蓝渐变和实心黑色菱形，移除底部标记图例。弱信号面板默认自动放大并在 T 前标注倍数，也可在 Publication 页指定 `1, 1, 10` 等自定义倍数；全部面板仍共用色标，原始追踪数据保持不变。
- **v0.2.27 固定 ky 追踪**：FULLT Trace Studio 将最初匹配到的 ky 保持不变，只在 `ky′ = ky` 的分支选取最正/最负 T，沿 kx 逐步追踪；图片仅标注当前 kx、ky，移除 `next kx` 和 T 数值行。
- **v0.2.26 独立 FULLT Trace Studio**：`python cgyro_fullt_trace.py` 启动专门的追踪 GUI，也可从主工具 `Plot -> FULLT Trace Studio...` 打开。逐步追踪最大正 T 或最小负 T，默认四张图上下排列，共用一个色标；提供 PDF/SVG、600 dpi PNG/TIFF 和完整追踪数据导出。支持命令行批量出图，无需 pygacode；详见 [FULLT 追踪说明书](FULLT_TRACE_GUIDE.md)。
- **v0.2.25 ky 显示约定**：普通谱图和选择器采用正 ky 表示；FULLT 保留正负 partner 分支并统一坐标约定。FULLT 图片移除标题中的 `FULLT asym`、`T` 下标中的 `asym`、色标标题及 source ky index。
- **v0.2.21 HTTP 代理更新**: 版本检查和 Git 更新支持 HTTP CONNECT；未保存连接配置时默认使用 `http://47.102.120.146:18889`。在 `Help -> Update Connection...` 可选择 HTTP/Direct/SOCKS/SSH；命令行支持 `--http-proxy [URL]`。只影响工具更新，不改系统代理或 Git 全局配置。见 [HTTP 代理说明](UPDATE_PROXY.md)。
- **v0.2.20 跨机器压缩读取**: 工具自带 FULLT 原格式/FTZ v1 按需读取层，不再要求外部 pygacode 含定制压缩模块。更新后安装 `requirements-compression.txt` 即可读取压缩图、跨 Kx 追踪和导出，无需整文件落盘解压。普通场/通量仍需 pygacode；提供无窗口检查命令 `python cgyro_runtime_check.py`。见 [压缩读取与迁移说明](FULLT_COMPRESSED_READING.md)。
- **DZ 二维谱图**: 在 `Energy balance -> Single plot` 中选择 `Quantity: DZ`、`X-axis: vs kxky`，绘制所选时间窗内的 $\langle D_r+D_\theta+D_c\rangle_t$。支持主离子、电子或物种求和，保留各谱点的正负值；`ky scan` 不限制二维图的 ky 范围，支持现有图片数据导出。
- **说明书编码兼容**: 内置 Help 阅读器兼容被 JSON/旧环境转义为 `\uXXXX` 的说明书文本，并使用 ASCII 项目符号避免旧 Tk 字体显示转义串。
- **内置用户说明书**: 新增 `USER_GUIDE.md`，可通过 `Help -> User Guide...` 或 `F1` 在程序内离线查看和搜索，不依赖浏览器。
- **左侧栏布局优化**: Cases 固定在顶部、Plot setup 独立滚动、Plot 与翻页操作固定在底部；case 列表新增独立滚动条和紧凑的两行管理按钮。
- **菜单栏重构**: 顶部菜单按 `File / Cases / Data / Plot / Help` 重新分组，时间窗、平均方式和坐标轴设置集中到 `Plot`，并增加工作区、case、导出、绘图等常用快捷键。
- **Lock selection**: 在 case 列表下方锁定当前选择，切换绘图类型或其他 Plot Options 时不再退回默认的全部 case；状态会随 workspace 保存和恢复。
- **独立滚动区域**: case 列表滚动时不再同步带动外层左侧控制面板。
- **更新后自动恢复**: 通过 Git 更新后自动重启程序，并恢复已加载算例、选中状态、绘图选项、窗口布局；若更新前已有图像则自动重绘。
- **File -> Save workspace / Load workspace**: 可将当前加载的案例列表、选中案例和主要绘图选项保存为 JSON workspace，并在之后恢复同一绘图环境。默认保存/加载目录优先使用 `/data/share/$USER`。
- **Fluctuation 1D Advanced 模式**: 可为每个 case 单独设置绘图使用的 `kx` 和 `ky`；留空表示对该方向取平均，配置会随 workspace 保存和恢复。
- **命令行更新**: 可使用 `python cgyro_comparison.py --check-update` 检查版本，或使用 `python cgyro_comparison.py --update` 通过 `git pull --ff-only` 更新；也可直接运行 `python cgyro_update.py --update`。
- **老版本 Git 兼容**: 更新命令通过进程工作目录执行 Git，不依赖 `git -C`，适用于部分 OMFIT 环境中的旧版 Git。
- **更老版本 Git 兼容**: 使用 `git symbolic-ref HEAD` 判断当前分支，不依赖 `git branch --show-current`。
- **Data -> Save current plot data**: 可将当前图中的曲线或二维图数据导出为 Origin 友好的竖排文本表。单数据集格式为 `X  Y  Z`，多数据集格式为 `X  Y  Z  Dataset`。
- **统一导出目录**: readable bin export、plot data export 和 workspace 文件默认从 `/data/share/$USER` 开始选择，若该目录不存在则回退到 `/data/share` 或当前工作目录。
- **时间窗模式**: 支持 Manual Start/End、Full range、Last percent 和 Last duration，便于快速切换全时段、后半段统计或固定长度平均窗口。
- **一致的案例配色**: Fluctuation/Phi 相关一维图中，同一个 case 的 `n=0` 与 `n>0` 使用一致颜色族，并通过线型区分，方便多案例对比。
- **Fluctuation 2D 频谱视图**: Fluctuation 2D 增加 `vs kxky` 视图，可按当前 Moment 直接绘制 `(kx, ky)` 平面上的时均涨落幅值图。
- **Energy balance / FULLT 可视化增强**: Energy balance 增加 `vs kxky` 映射，FULLT transfer map 使用固定 source ky，显示目标 `(kx, ky)` 平面上的传输分布，并支持实部、虚部和绝对值选择。

### 1. 数据加载与管理
- **Add Case**: 选择单个 CGYRO 模拟目录加载。
- **Add Group**: 选择父目录，批量加载其下的所有有效 CGYRO 模拟子目录。
- **Remove/Remove All**: 从列表中移除已加载的案例。
- **Species Detection**: 自动检测加载案例中包含的粒子种类（如 Electron, Deuterium, Tritium, Impurities 等），并在下拉菜单中列出。
- **Workspace Save/Load**: 保存或恢复当前案例列表、选中状态和绘图控制参数。

### 2. 绘图类型 (Plot Types)

工具支持多种绘图模式，通过下拉菜单选择：

*   **Frequency**: 模的实频 $\omega$ vs $k_y$。
*   **Growth Rate**: 模的增长率 $\gamma$ vs $k_y$。
*   **Energy Flux vs ky**: 能量通量谱 $Q/Q_{GB,D}$ vs $k_y$。
*   **Energy Flux vs Time**: 能量通量随时间演化 $Q(t)$。
*   **Particle Flux vs ky**: 粒子通量谱 $\Gamma/\Gamma_{GB,D}$ vs $k_y$。
*   **Particle Flux vs Time**: 粒子通量随时间演化 $\Gamma(t)$。
*   **Phi FFT**: 电势 $\phi$ 的频谱分析（$\omega$ vs $k_y$ 等高线图）。
*   **Fluctuation 2D**: 支持实空间动画（$x$ vs $y$）、时空等高线（$x$ vs $t$）和频谱平面图（$k_x$ vs $k_y$）。
*   **Energy Balance**: 支持 zonal/non-zonal energy balance、单量曲线、`vs kxky` 映射和 FULLT transfer map。

### 3. 选项与控制

*   **Species**: 选择要分析的粒子种类。
*   **Divide by ky**: 将 Frequency 或 Growth Rate 除以 $k_y$ 进行归一化显示。
*   **Plot All Species (First Case Only)**:
    *   仅适用于 Flux 相关绘图。
    *   勾选后，将忽略 "Species" 选择，直接绘制第一个选中案例中**所有**粒子种类的通量曲线，方便进行多粒子对比。
*   **Time Range (Start/End)**:
    *   指定绘图的时间窗口。
    *   对于 "vs ky" 图，取该时间段内的平均值。
    *   对于 "vs Time" 图，在该时间段内计算平均值和标准差。
    *   对于 "Fluctuation 2D"，播放该时间段内的动画。
*   **Moment**:
    *   仅用于 "Fluctuation 2D" 模式。
    *   可选择绘制的物理量：`Phi` (电势), `Density` (密度), `Energy` (能量), `Temperature` (温度), `Apar`, `Bpar`。
*   **Fluctuation 2D View**:
    *   `vs xy` 绘制实空间动画，`vs xt` 绘制时空等高线，`vs kxky` 绘制当前 Moment 的频谱平面图。
*   **Data Export**:
    *   `Save current plot data` 将当前图像数据导出为 tab 分隔的 `X Y Z` 文本，适合直接导入 Origin。
    *   对多条曲线或多个二维数据集，导出文件会额外包含 `Dataset` 列用于区分来源。

## 使用说明

1.  **启动程序**: 运行 `python cgyro_comparison.py`。
2.  **加载数据**: 点击 "Add Case" 或 "Add Group" 加载数据目录。
3.  **选择绘图**:
    *   在左侧列表中选择一个或多个案例。
    *   在 "Plot Type" 下拉菜单中选择所需的图表类型。
4.  **配置参数**:
    *   根据需要设置时间范围、粒子种类等选项。
    *   若要查看所有粒子的通量对比，勾选 "Plot All Species"。
5.  **绘图**: 点击 "Plot" 按钮生成图像。
6.  **动画**: 若选择了 "Fluctuation 2D" 并指定了时间范围，程序将自动播放动画。

## 注意事项

*   **Fluctuation 2D** 和 **Phi FFT** 模式一次只能处理一个案例。如果选择了多个案例，程序将默认只处理第一个。
*   **Temperature** 涨落是根据密度 ($\delta n$) 和能量 ($\delta e$) 涨落计算得出的：$\delta T = \frac{2}{3}\delta e - T_0 \delta n$。
*   程序会自动尝试识别粒子名称（如 Electron, Deuterium），如果无法识别，将显示为 `Ion (Z=..., M=...)`。

## 依赖库

*   `tkinter`
*   `matplotlib`
*   `numpy`
*   `pygacode` (GACODE 的 Python 接口)
*   `zstandard`（读取压缩 FULL_T_ASYM 时需要；原格式按需读取不依赖它）

### 其他机器更新与安装

在工具目录中，用启动 GUI 的同一个 Python 环境执行：

```sh
git pull --ff-only
python -m pip install -r requirements-compression.txt
python cgyro_runtime_check.py
python cgyro_comparison.py
```

Windows/Linux 均使用上述命令；不要复制另一台机器的 `.runtime` 二进制库。
服务器无法访问软件源时，见 [离线安装](FULLT_COMPRESSED_READING.md#离线安装)。
本次只更新后处理工具，无需重新编译 CGYRO，也不修改已有输出。

### 普通 pygacode 与本机配置

普通场/通量的 pygacode 选择顺序为：显式 `GACODE_ROOT` → 工具目录中的 `cgyro_runtime.local.json` → 原有相邻目录/已安装的 pygacode。
本机配置示例（仅在原环境找不到 pygacode 或需要指定另一份时使用；根目录需包含 `f2py/pygacode/cgyro/data.py`，**不要求**含压缩模块）：

```json
{"gacode_root": "../gacode"}
```

相对路径以工具目录为准，不随终端当前目录改变。配置了不存在的目录、配置损坏、或已载入另一份 pygacode 时会明确报错，不会悄悄改用旧读取器。更换配置后应重启 GUI。

可选依赖的私有目录是 `.runtime/python/<cache_tag>-<platform>/`，例如 CPython 3.12 Windows x64 使用 `.runtime/python/cpython-312-win-amd64/`。只加载匹配当前解释器的目录，不能把 Windows 或其他 Python 版本的二进制依赖直接拿到 Linux/另一解释器使用。也可在启动工具的同一个 Python 环境中安装 `zstandard`。

`cgyro_runtime.local.json` 和 `.runtime/` 属于本机配置，已加入 Git 忽略列表。压缩算例需保留配对的 `.ftz/.fti`、原输入/网格/时间元数据，并正确设置 `FULL_T_ASYM_COMPRESSION=1`；格式冲突或损坏仍会报错。
