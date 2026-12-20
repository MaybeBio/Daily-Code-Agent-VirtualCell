"""Gradio web entry point for VirtuMac-Live Morphogenetic Simulator.

Usage:
    python app.py
    python app.py --host 0.0.0.0 --port 7860 --assets-dir assets
"""

from __future__ import annotations

import argparse
import os
import warnings
from pathlib import Path
from typing import Optional

# Configure Matplotlib cache directory on Linux containers before importing pyplot.
if os.name != "nt":
    os.environ.setdefault("MPLCONFIGDIR", "/tmp/matplotlib_cache")

# Bypass local proxy for loopback health checks on Windows workstations.
for _proxy_key in ("NO_PROXY", "no_proxy"):
    _cur = os.environ.get(_proxy_key, "")
    _loopback = "localhost,127.0.0.1,0.0.0.0,::1"
    if "127.0.0.1" not in _cur:
        os.environ[_proxy_key] = f"{_cur},{_loopback}" if _cur else _loopback

import gradio as gr

from src.config import AssetBundle, DEMO_CHOICES, VIEW_MODE_CHOICES, load_assets
from src.inference import run_custom_fov_pipeline
from src.kinetics import compute_kinetics_and_morph_params
from src.morph_engine import attach_morph_objects, load_demo_state
from src.visualization import (
    build_telemetry_md,
    render_fast_dashboard,
    render_morphing_fov,
    render_zoomed_pioneer_morph_strip,
)

warnings.filterwarnings("ignore")


def render_all(
    state,
    time_h: float,
    blockade_pct: float,
    view_mode: str,
    morph_gain: float,
    show_ghost: bool,
    show_pioneers: bool,
    split_view: bool,
    assets: AssetBundle,
):
    """Run blind kinetics calculation and render all three interactive panels."""
    if state is None:
        state = load_demo_state("M2", assets)
    kin = compute_kinetics_and_morph_params(state, time_h, blockade_pct, assets)
    main_img, top4_cache, med_ecc, med_ar = render_morphing_fov(
        state, kin, time_h, view_mode, morph_gain, show_ghost, show_pioneers, split_view
    )
    pioneer_img = render_zoomed_pioneer_morph_strip(
        state, kin, top4_cache, time_h, show_ghost, assets
    )
    dash_img = render_fast_dashboard(state, kin, time_h, assets)
    md = build_telemetry_md(state, kin, time_h, blockade_pct, med_ecc, med_ar)
    return main_img, pioneer_img, dash_img, md


def build_app(assets_dir: Optional[Path] = None) -> gr.Blocks:
    """Assemble and return the Gradio Blocks application."""
    assets = load_assets(assets_dir)
    init_state = load_demo_state("M2", assets)
    init_main, init_pioneer, init_dash, init_md = render_all(
        init_state, 12.0, 0.0, "morph_only", 1.1, True, True, False, assets
    )

    def _cb_render(state, time_h, blockade_pct, view_mode, morph_gain, show_ghost, show_pioneers, split_view):
        return render_all(
            state, time_h, blockade_pct, view_mode, morph_gain, show_ghost, show_pioneers, split_view, assets
        )

    def _cb_select_demo(group_key, time_h, blockade_pct, view_mode, morph_gain, show_ghost, show_pioneers, split_view):
        st = load_demo_state(group_key, assets)
        return (st,) + render_all(
            st, time_h, blockade_pct, view_mode, morph_gain, show_ghost, show_pioneers, split_view, assets
        )

    def _cb_run_custom(actin_file, dapi_file, time_h, blockade_pct, view_mode, morph_gain, show_ghost, show_pioneers, split_view):
        if actin_file is None:
            raise gr.Error("请先上传一张 2h F-actin 荧光图像（支持 .tif / .png / .jpg）。")
        actin_path = actin_file if isinstance(actin_file, str) else actin_file.name
        dapi_path = None
        if dapi_file is not None:
            dapi_path = dapi_file if isinstance(dapi_file, str) else dapi_file.name
        try:
            st = run_custom_fov_pipeline(actin_path, dapi_path, assets=assets)
            st = attach_morph_objects(st)
        except Exception as exc:
            raise gr.Error(str(exc)) from exc
        return (st,) + render_all(
            st, time_h, blockade_pct, view_mode, morph_gain, show_ghost, show_pioneers, split_view, assets
        )

    with gr.Blocks(title="VirtuMac-Live Morphogenetic Simulator", theme=gr.themes.Soft()) as demo:
        gr.Markdown(
            "# VirtuMac-Live — 2h 巨噬细胞形态动力学与虚拟通路阻断模拟器\n"
            "**上传任意 2h F-actin 细胞骨架图像 → 拖动时间进度条与虚拟通路阻断条，"
            "实时观察单细胞纺锤体拉长、伪足外延及阻断后回缩变圆**\n\n"
            "由 **DINOv2 ViT-S/14 (`FluoNorm`)** + **5-Seed Gated Attention-MIL** 驱动："
            "所有内置测试视野与上传图像均走 100% 统一盲测推理，并从 1,200 颗真实 6h 细胞库中给出零幻觉潜空间参照。"
        )

        active_state = gr.State(value=init_state)

        with gr.Row():
            with gr.Column(scale=4):
                with gr.Tabs():
                    with gr.TabItem("上传我的 2h 显微图像"):
                        up_actin = gr.File(
                            label="1) 上传 2h F-actin 图像（单通道原图或合成图，支持 .tif / .png / .jpg）",
                            file_types=["image", ".tif", ".tiff"],
                        )
                        up_dapi = gr.File(
                            label="2)（可选）上传配对 2h DAPI 核图（提升粘连细胞切分精度）",
                            file_types=["image", ".tif", ".tiff"],
                        )
                        run_custom_btn = gr.Button("解析细胞并启动实时变形模拟", variant="primary")

                    with gr.TabItem("内置 4 组零等待真实视野"):
                        demo_radio = gr.Radio(
                            choices=DEMO_CHOICES,
                            value="M2",
                            label="一键切换 4 组脱敏 2h 真实测试视野（0 秒切换）",
                        )

                gr.Markdown("### 交互控制面板 / Interactive Controls")
                time_slider = gr.Slider(
                    minimum=2.0,
                    maximum=18.0,
                    value=12.0,
                    step=0.5,
                    label="时间进度条 t / Incubation Time (2h -> 18h)",
                )
                blockade_slider = gr.Slider(
                    minimum=0.0,
                    maximum=100.0,
                    value=0.0,
                    step=5.0,
                    label="Virtual Pathway Blockade / 虚拟通路阻断强度 (0% -> 100% 伪足回缩变圆)",
                )
                with gr.Accordion("高级显示选项 / Advanced Display Options（仅视觉倍率，不影响预测数据）", open=False):
                    morph_gain_slider = gr.Slider(
                        minimum=0.6,
                        maximum=1.6,
                        value=1.1,
                        step=0.1,
                        label="形态形变视觉增益 / Visual Morph Gain (默认 1.1x)",
                    )
                view_mode_radio = gr.Radio(
                    choices=VIEW_MODE_CHOICES,
                    value="morph_only",
                    label="主画布渲染模式 / Canvas Render Mode",
                )
                with gr.Row():
                    ghost_chk = gr.Checkbox(value=True, label="显示 2h 原始轮廓对照线")
                    pioneer_chk = gr.Checkbox(value=True, label="高亮 Top-4 先锋细胞")
                    split_chk = gr.Checkbox(value=False, label="左右分屏 (2h原图 vs 变形后)")

                telemetry_md = gr.Markdown(value=init_md)

            with gr.Column(scale=8):
                gr.Markdown("**1. 整视野单细胞原位物理变形画布**（青色虚影 = 2h 起始轮廓）")
                main_canvas = gr.Image(
                    value=init_main,
                    label="1. 整视野单细胞原位物理变形画布（青色虚影 = 2h 起始轮廓）",
                    type="numpy",
                    show_label=False,
                )
                gr.Markdown(
                    "**2. Top-4 先锋细胞 4x 实时变形视窗**（上排：实时变形 | 下排：真实 6h 潜空间检索）"
                )
                pioneer_strip = gr.Image(
                    value=init_pioneer,
                    label="2. Top-4 先锋细胞 4x 实时变形视窗（上排：实时变形 | 下排：真实 6h 潜空间检索）",
                    type="numpy",
                    show_label=False,
                )
                gr.Markdown("**3. 2h -> 18h 极化动力学曲线与 DINOv2 UMAP 潜空间轨迹罗盘**")
                dash_plot = gr.Image(
                    value=init_dash,
                    label="3. 2h -> 18h 极化动力学曲线与 DINOv2 UMAP 潜空间轨迹罗盘",
                    type="numpy",
                    show_label=False,
                )

        ctrl_inputs = [
            active_state,
            time_slider,
            blockade_slider,
            view_mode_radio,
            morph_gain_slider,
            ghost_chk,
            pioneer_chk,
            split_chk,
        ]
        outputs_all = [main_canvas, pioneer_strip, dash_plot, telemetry_md]

        for comp in (
            time_slider,
            blockade_slider,
            view_mode_radio,
            morph_gain_slider,
            ghost_chk,
            pioneer_chk,
            split_chk,
        ):
            comp.change(fn=_cb_render, inputs=ctrl_inputs, outputs=outputs_all, show_progress="hidden")

        demo_radio.change(
            fn=_cb_select_demo,
            inputs=[
                demo_radio,
                time_slider,
                blockade_slider,
                view_mode_radio,
                morph_gain_slider,
                ghost_chk,
                pioneer_chk,
                split_chk,
            ],
            outputs=[active_state] + outputs_all,
        )

        run_custom_btn.click(
            fn=_cb_run_custom,
            inputs=[
                up_actin,
                up_dapi,
                time_slider,
                blockade_slider,
                view_mode_radio,
                morph_gain_slider,
                ghost_chk,
                pioneer_chk,
                split_chk,
            ],
            outputs=[active_state] + outputs_all,
        )

    return demo


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Launch the VirtuMac-Live Gradio simulator.")
    parser.add_argument(
        "--assets-dir",
        type=Path,
        default=None,
        help="Path to the directory containing live_config.json and .npz bundles.",
    )
    parser.add_argument(
        "--host",
        type=str,
        default=None,
        help="Server bind address (defaults to 127.0.0.1 locally on Windows, 0.0.0.0 on Linux).",
    )
    parser.add_argument(
        "--port",
        type=int,
        default=int(os.environ.get("GRADIO_SERVER_PORT", os.environ.get("PORT", 7860))),
        help="Server listen port (default: 7860).",
    )
    parser.add_argument(
        "--share",
        action="store_true",
        help="Create a temporary public Gradio share link.",
    )
    parser.add_argument(
        "--no-browser",
        action="store_true",
        help="Disable automatic browser launch on local desktop.",
    )
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    app = build_app(assets_dir=args.assets_dir)

    is_windows_local = (os.name == "nt") and not any(
        os.environ.get(k)
        for k in ("SPACE_ID", "MODELSCOPE_ENVIRONMENT", "STUDIO_ID", "GRADIO_SERVER_NAME")
    )
    server_name = args.host or (
        "127.0.0.1" if is_windows_local else os.environ.get("GRADIO_SERVER_NAME", "0.0.0.0")
    )
    open_browser = is_windows_local and (not args.no_browser)

    app.launch(
        server_name=server_name,
        server_port=args.port,
        share=args.share,
        inbrowser=open_browser,
    )


if __name__ == "__main__":
    main()
