# Render Movie S1 and Movie S2

## Rendering environment

Rendering is separate from the model runs. Use 64-bit Python 3.12 on Windows. The tested renderer uses NumPy, Pillow, skia-python 144.1 and FFmpeg 9.0 with the libx264 encoder. Both movies can be rendered directly from the saved recordings without CUDA or a C++ compiler.

From the directory containing this guide, activate the Python environment and run the following in Command Prompt.

~~~bat
python -m pip install -r requirements-render.txt
python -c "import numpy, PIL, skia"
where ffmpeg
ffmpeg -hide_banner -encoders | findstr libx264
dir C:\Windows\Fonts\arial.ttf C:\Windows\Fonts\arialbd.ttf
cd common_pool_extension
~~~

Ensure the video encoder list contains libx264. If needed, add the FFmpeg bin directory to PATH. The font function in canvas.py reads Arial and Arial Bold from the Windows Fonts directory. Adjust those two paths if your fonts are elsewhere.

## Render the movies

Movie S1 uses three recordings named `results/vol_*_200.npz`. Movie S2 uses `results/map.npz`. From `common_pool_extension`, run the following commands.

~~~bat
python -B s1.py render
python -B s2.py render
~~~

The scripts write silent 1920 × 1080 MP4 files at 30 frames per second to `Movies`. Movie S1 compares three network SR volumes during 3 Hz stimulation. Movie S2 shows a 4 s pulse of acetylcholine applied to the central cells with peripheral SR uptake intact or inhibited.

## Regenerate the recordings

To repeat the simulations, use the [C++ build environment](README.md#simulation-environment). In a working copy of `common_pool_extension`, run the following before rendering.

~~~bat
call compile.cmd
python -B volume3.py
python -B confirm.py
~~~

The first simulation calculates voltage and SR calcium for Movie S1. The second includes the 5 × 5 array in Movie S2.
