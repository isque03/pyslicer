"""Demo driver and preview CLI flows, with network, subprocess and browser faked."""

import subprocess
import sys
from pathlib import Path

import pytest

import pyslicer.demo as demo
from pyslicer.cli import build_arg_parser as slicer_parser
from pyslicer.cli import run
from pyslicer.preview.__main__ import main as preview_main

CUBE = Path(__file__).parent / "fixtures" / "cube_10mm.stl"


def test_download_benchy_writes_stl_and_license_then_reuses(monkeypatch, tmp_path, capsys):
    calls = []

    def fake_retrieve(url, dest):
        calls.append(url)
        Path(dest).write_bytes(b"solid x")

    monkeypatch.setattr(demo.urllib.request, "urlretrieve", fake_retrieve)
    stl = tmp_path / "s" / "3DBenchy.stl"
    assert demo.download_benchy(stl) == stl
    assert stl.read_bytes() == b"solid x" and not stl.with_suffix(".stl.part").exists()
    assert (tmp_path / "s" / "3DBenchy.LICENSE.txt").read_text()
    demo.download_benchy(stl)  # existing file: no second download
    assert len(calls) == 1 and "Using existing" in capsys.readouterr().out
    demo.download_benchy(stl, force=True)
    assert len(calls) == 2


def test_download_benchy_cleans_partial_file_on_error(monkeypatch, tmp_path):
    def boom(url, dest):
        Path(dest).write_bytes(b"half")
        raise OSError("network down")

    monkeypatch.setattr(demo.urllib.request, "urlretrieve", boom)
    stl = tmp_path / "3DBenchy.stl"
    with pytest.raises(OSError):
        demo.download_benchy(stl)
    assert not stl.exists() and not list(tmp_path.glob("*.part"))


def test_slice_benchy_invokes_module_cli(monkeypatch, tmp_path):
    seen = {}
    monkeypatch.setattr(
        demo.subprocess, "run", lambda cmd, check: seen.update(cmd=cmd, check=check)
    )
    demo.slice_benchy(
        tmp_path / "a.stl", tmp_path / "out" / "a.gcode", tmp_path / "a.html",
        layer_height=0.3, num_perimeters=4,
    )
    cmd = seen["cmd"]
    assert cmd[:3] == [sys.executable, "-m", "pyslicer"] and seen["check"] is True
    assert cmd[cmd.index("-l") + 1] == "0.3" and cmd[cmd.index("-n") + 1] == "4"
    assert cmd[cmd.index("--html-preview") + 1].endswith("a.html")
    assert (tmp_path / "out").is_dir()


def _fake_run(returncode):
    return lambda cmd, check=False: subprocess.CompletedProcess(cmd, returncode)


@pytest.mark.parametrize(
    "platform,expected_cmd", [("darwin", "open"), ("linux", "xdg-open")]
)
def test_open_in_browser_falls_back_to_system_opener(monkeypatch, tmp_path, platform, expected_cmd):
    seen = []
    monkeypatch.setattr("webbrowser.open", lambda uri: False)
    monkeypatch.setattr(sys, "platform", platform)
    monkeypatch.setattr(
        demo.subprocess, "run",
        lambda cmd, check=False: seen.append(cmd) or subprocess.CompletedProcess(cmd, 0),
    )
    html = tmp_path / "p.html"
    html.write_text("x")
    demo.open_in_browser(html)
    assert seen[0][0] == expected_cmd


def test_open_in_browser_windows_startfile(monkeypatch, tmp_path):
    opened = []
    monkeypatch.setattr("webbrowser.open", lambda uri: False)
    monkeypatch.setattr(sys, "platform", "win32")
    monkeypatch.setattr("os.startfile", opened.append, raising=False)
    html = tmp_path / "p.html"
    html.write_text("x")
    demo.open_in_browser(html)
    assert opened and opened[0].endswith("p.html")

    def fail(path):
        raise OSError("nope")

    monkeypatch.setattr("os.startfile", fail, raising=False)
    with pytest.raises(RuntimeError, match="Failed to open browser"):
        demo.open_in_browser(html)


def test_open_in_browser_opener_failure_raises(monkeypatch, tmp_path):
    monkeypatch.setattr("webbrowser.open", lambda uri: False)
    monkeypatch.setattr(sys, "platform", "darwin")
    monkeypatch.setattr(demo.subprocess, "run", _fake_run(1))
    with pytest.raises(RuntimeError):
        demo.open_in_browser(tmp_path / "p.html")


def _stub_pipeline(monkeypatch, *, html_written=True):
    def fake_download(stl, force=False):
        stl.parent.mkdir(parents=True, exist_ok=True)
        stl.write_text("solid")
        return stl

    def fake_slice(stl, gcode, html, **kw):
        gcode.write_text(";; New Layer Z: 0.2\nG1 X0 Y0 Z0.2\n")
        if html_written:
            html.write_text("<html></html>")

    monkeypatch.setattr(demo, "download_benchy", fake_download)
    monkeypatch.setattr(demo, "slice_benchy", fake_slice)


def test_main_happy_path_no_open(monkeypatch, tmp_path, capsys):
    _stub_pipeline(monkeypatch)
    assert demo.main(["--samples-dir", str(tmp_path), "--no-open"]) == 0
    assert "Preview written" in capsys.readouterr().out


def test_main_opens_browser_and_reports_failure(monkeypatch, tmp_path, capsys):
    _stub_pipeline(monkeypatch)
    opened = []
    monkeypatch.setattr(demo, "open_in_browser", opened.append)
    assert demo.main(["--samples-dir", str(tmp_path)]) == 0 and opened

    def refuse(path):
        raise RuntimeError("no browser")

    monkeypatch.setattr(demo, "open_in_browser", refuse)
    assert demo.main(["--samples-dir", str(tmp_path)]) == 1
    assert "no browser" in capsys.readouterr().err


def test_main_error_paths(monkeypatch, tmp_path, capsys):
    def bad_download(stl, force=False):
        raise OSError("offline")

    monkeypatch.setattr(demo, "download_benchy", bad_download)
    assert demo.main(["--samples-dir", str(tmp_path), "--no-open"]) == 1
    assert "Download failed: offline" in capsys.readouterr().err

    _stub_pipeline(monkeypatch)

    def failing_slice(*a, **k):
        raise subprocess.CalledProcessError(3, "x")

    monkeypatch.setattr(demo, "slice_benchy", failing_slice)
    assert demo.main(["--samples-dir", str(tmp_path), "--no-open"]) == 3

    _stub_pipeline(monkeypatch, html_written=False)
    assert demo.main(["--samples-dir", str(tmp_path / "x"), "--no-open"]) == 1
    assert "Preview not found" in capsys.readouterr().err


def test_main_skip_slice_uses_existing_preview(monkeypatch, tmp_path):
    _stub_pipeline(monkeypatch)
    (tmp_path / "3DBenchy_preview.html").write_text("<html></html>")
    monkeypatch.setattr(demo, "slice_benchy", lambda *a, **k: pytest.fail("sliced"))
    assert demo.main(["--samples-dir", str(tmp_path), "--no-open", "--skip-slice"]) == 0


def test_main_readme_gif_paths(monkeypatch, tmp_path, capsys):
    _stub_pipeline(monkeypatch)
    written = []
    monkeypatch.setattr("pyslicer.preview.render_anim.require_gif_support", lambda: None)
    monkeypatch.setattr(
        demo, "write_readme_gif", lambda gcode, gif, **kw: written.append(gif) or gif
    )
    gif = tmp_path / "out.gif"
    assert demo.main(["--samples-dir", str(tmp_path), "--no-open", "--write-readme-gif", str(gif)]) == 0
    assert written == [gif]

    def bad_gif(*a, **k):
        raise ValueError("bad gcode")

    monkeypatch.setattr(demo, "write_readme_gif", bad_gif)
    assert demo.main(["--samples-dir", str(tmp_path), "--no-open", "--write-readme-gif", str(gif)]) == 1
    assert "bad gcode" in capsys.readouterr().err

    def unsupported():
        raise ImportError("Pillow too old")

    monkeypatch.setattr("pyslicer.preview.render_anim.require_gif_support", unsupported)
    assert demo.main(["--samples-dir", str(tmp_path), "--no-open", "--write-readme-gif"]) == 1
    assert "Pillow too old" in capsys.readouterr().err


def test_write_readme_gif_renders_real_gif(tmp_path):
    pytest.importorskip("PIL")
    from pyslicer.preview.render_anim import require_gif_support

    try:
        require_gif_support()
    except ImportError:
        pytest.skip("GIF support needs Python 3.11+ and Pillow 13")
    gcode = tmp_path / "t.gcode"
    gcode.write_text(
        ";; New Layer Z: 0.2\nG1 F1200 X0 Y0 Z0.2\nG1 X10 Y0 E1\nG1 X10 Y10 E2\n"
    )
    gif = demo.write_readme_gif(gcode, tmp_path / "t.gif", max_sim_seconds=1.0)
    assert Path(gif).read_bytes()[:3] == b"GIF"


def test_preview_cli_writes_html_and_reports_errors(tmp_path, capsys):
    gcode = tmp_path / "t.gcode"
    gcode.write_text(";; New Layer Z: 0.2\nG1 F1200 X0 Y0 Z0.2\nG1 X10 Y0 E1\n")
    out = tmp_path / "p.html"
    preview_main([str(gcode), str(out), "-t", "Title", "-s", "Sub", "--nozzle-diameter", "0.4"])
    html = out.read_text()
    assert "Title" in html and str(out.resolve()) in capsys.readouterr().out
    with pytest.raises(SystemExit) as exc:
        preview_main([str(tmp_path / "missing.gcode"), str(out)])
    assert exc.value.code == 2


def test_slicer_run_writes_html_preview(tmp_path):
    out, html = tmp_path / "c.gcode", tmp_path / "c.html"
    run(slicer_parser().parse_args(
        [str(CUBE), str(out), "-l", "2.0", "-n", "1", "--html-preview", str(html)]
    ))
    assert out.stat().st_size > 0
    page = html.read_text()
    assert "<html" in page.lower() and "cube_10mm.stl" in page
