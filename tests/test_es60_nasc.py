"""
Unit and end-to-end integration tests for `es60_nasc`.
"""

from __future__ import annotations

import tempfile
import unittest
from pathlib import Path

import numpy as np

from es60_nasc import (
    ES60PipelineConfig,
    GridConfig,
    MaskConfig,
    SA_TO_NASC,
    compute_sv,
    detect_seabed_and_mask,
    estimate_and_remove_dither,
    interpolate_ping_track,
    process_raw_files,
    read_es60_raw,
    write_synthetic_es60_raw,
)
from es60_nasc.raw_reader import NMEARecord


class TestES60NascPipeline(unittest.TestCase):
    def test_dither_phase_recovery_and_already_clean_guard(self) -> None:
        """2,721-ping triangle wave is accurately recovered and clean files are not corrupted."""
        with tempfile.TemporaryDirectory() as tmp:
            raw_dithered = Path(tmp) / "dithered.raw"
            true_phase = 1937
            write_synthetic_es60_raw(
                raw_dithered,
                n_pings=2800,
                n_samples=300,
                inject_dither=True,
                dither_phase_offset=true_phase,
            )
            parsed = read_es60_raw(raw_dithered)
            ch = parsed.channels[1]

            pwr_corr, diag = estimate_and_remove_dither(
                ch.power_raw, ch.sample_offset, mode="auto"
            )
            self.assertTrue(diag.applied)
            self.assertEqual(diag.phase_offset_pings, true_phase)
            self.assertAlmostEqual(diag.fitted_half_amplitude_db, 0.5, delta=0.03)
            self.assertGreater(diag.correlation, 0.98)

            # Residual variation on constant transmit ringdown sample 1 should be < 0.015 dB (1 LSB)
            ringdown_std_before = float(np.std(ch.power_raw[:, 1] * (10.0 * np.log10(2.0) / 256.0)))
            ringdown_std_after = float(np.std(pwr_corr[:, 1]))
            self.assertGreater(ringdown_std_before, 0.25)
            self.assertLess(ringdown_std_after, 0.015)

            # Verify an already-clean (un-dithered) file is NOT double-corrected in 'auto' mode
            raw_clean = Path(tmp) / "clean.raw"
            write_synthetic_es60_raw(
                raw_clean,
                n_pings=1500,
                n_samples=300,
                inject_dither=False,
            )
            parsed_clean = read_es60_raw(raw_clean)
            ch_clean = parsed_clean.channels[1]
            _, diag_clean = estimate_and_remove_dither(
                ch_clean.power_raw, ch_clean.sample_offset, mode="auto"
            )
            self.assertFalse(diag_clean.applied)

    def test_analytical_sv_and_nasc_recovery_with_seabed_exclusion(self) -> None:
        """
        Verify end-to-end NASC recovery matches theoretical `4 * pi * 1852^2 * 10^(Sv/10) * H`
        while completely excluding the strong `-16 dB` seabed echo below 95 m.
        """
        with tempfile.TemporaryDirectory() as tmp:
            raw_path = Path(tmp) / "analytic.raw"
            out_dir = Path(tmp) / "out"
            layer_sv_db = -55.0
            # Place a 30-60 m fish layer (-55 dB) above a flat 95 m seabed (-16 dB)
            write_synthetic_es60_raw(
                raw_path,
                n_pings=1400,
                n_samples=650,
                scattering_layers=[(30.0, 60.0, layer_sv_db)],
                background_sv_db=-110.0,
                seabed_start_depth_m=95.0,
                seabed_end_depth_m=95.0,
                inject_dither=True,
                dither_phase_offset=812,
            )

            cfg = ES60PipelineConfig(
                dither_mode="auto",
                denoise=False,
                mask=MaskConfig(
                    surface_exclusion_m=5.0,
                    auto_bottom=True,
                    bottom_backstep_m=1.0,
                ),
                grid=GridConfig(
                    lat_step_deg=1.0,  # Single spatial cell so all pings aggregate together
                    lon_step_deg=1.0,
                    depth_step_m=10.0,
                    edsu_distance_nmi=0.5,
                ),
            )

            res = process_raw_files([raw_path], config=cfg, output_dir=out_dir)
            self.assertEqual(len(res.diagnostics), 1)
            self.assertTrue(res.diagnostics[0].dither_applied)
            self.assertEqual(res.diagnostics[0].n_bottom_detected_pings, 1400)

            # Check detected bottom depth is ~95.0 m (within 1 sample spacing ~0.19 m)
            wc_row = res.grid_water_column_nasc[0]
            self.assertAlmostEqual(float(wc_row["mean_bottom_depth_m"]), 95.0, delta=0.4)

            # Analytical NASC for a 10 m layer at -55.0 dB:
            expected_10m_nasc = SA_TO_NASC * (10.0 ** (layer_sv_db / 10.0)) * 10.0  # ~1366.28
            expected_total_nasc = 3.0 * expected_10m_nasc  # 30-40, 40-50, 50-60 m = 30 m total

            by_depth = {
                (float(r["depth_min_m"]), float(r["depth_max_m"])): r
                for r in res.grid_depth_nasc
            }

            for z_pair in [(30.0, 40.0), (40.0, 50.0), (50.0, 60.0)]:
                self.assertIn(z_pair, by_depth)
                obs_nasc = float(by_depth[z_pair]["nasc_m2_nmi2"])
                # Within 2.5% (discrete sample bin boundary quantization dr ~ 0.188 m over 10 m)
                self.assertAlmostEqual(
                    obs_nasc, expected_10m_nasc, delta=0.025 * expected_10m_nasc
                )
                self.assertAlmostEqual(float(by_depth[z_pair]["sv_mean_db"]), layer_sv_db, delta=0.15)

            # Ensure seabed echo (>= 95 m) did NOT leak into water-column NASC!
            # (If -16 dB seabed leaked even 1 m, NASC would jump by > 1,000,000 m^2/nmi^2!)
            self.assertNotIn((100.0, 110.0), by_depth)
            obs_wc_nasc = float(wc_row["water_column_nasc_m2_nmi2"])
            self.assertAlmostEqual(obs_wc_nasc, expected_total_nasc, delta=0.03 * expected_total_nasc)

            # Vertical additivity check: sum of layer `nasc_m2_nmi2` == `water_column_nasc_m2_nmi2`
            sum_layers = sum(float(r["nasc_m2_nmi2"]) for r in res.grid_depth_nasc)
            self.assertAlmostEqual(sum_layers, obs_wc_nasc, places=2)

            # Verify CSV and JSON outputs exist
            self.assertTrue((out_dir / "gridded_nasc_by_depth.csv").is_file())
            self.assertTrue((out_dir / "gridded_nasc_water_column.csv").is_file())
            self.assertTrue((out_dir / "edsu_nasc_by_depth.csv").is_file())
            self.assertTrue((out_dir / "processing_diagnostics.json").is_file())

    def test_antimeridian_dateline_interpolation(self) -> None:
        """Crossing ±180° in the Aleutians interpolates across 180° instead of 0° Greenwich."""
        # Two NMEA GGA fixes crossing from 179°57.0'E (+179.95°) to 179°57.0'W (-179.95°)
        def make_gga(ts: float, body: str) -> NMEARecord:
            chk = 0
            for ch in body:
                chk ^= ord(ch)
            return NMEARecord(timestamp_unix=ts, sentence=f"${body}*{chk:02X}")

        r1 = make_gga(1000.0, "GPGGA,000000.00,5200.0000,N,17957.0000,E,1,08,1.0,0.0,M,0.0,M,,")
        r2 = make_gga(1010.0, "GPGGA,000010.00,5200.0000,N,17957.0000,W,1,08,1.0,0.0,M,0.0,M,,")

        ping_times = np.array([1000.0, 1005.0, 1010.0], dtype=np.float64)
        track = interpolate_ping_track(ping_times, [r1, r2])
        self.assertTrue(track.has_valid_gps)
        # Midpoint must be right on the ±180° dateline (abs(lon) > 179.94), NOT near 0°!
        self.assertGreater(abs(float(track.longitude_deg[1])), 179.94)
        # Total distance for 0.1° lon at 52°N is 6.0 * cos(52°) ~= 3.694 nmi
        self.assertAlmostEqual(float(track.cumulative_distance_nmi[-1]), 6.0 * np.cos(np.deg2rad(52.0)), delta=0.05)

    def test_multifile_short_fragments_lock_exact_global_dither_phase(self) -> None:
        """
        Four sequential 450-ping `.raw` files (each < 1/6 of the 2,721-ping period)
        are stitched during pre-scan to lock the exact global triangle-wave phase.
        """
        with tempfile.TemporaryDirectory() as tmp:
            tmp_dir = Path(tmp)
            true_phase = 415
            t0 = 1719792000.0
            files = []
            for idx in range(4):
                fpath = tmp_dir / f"frag_{idx:02d}.raw"
                write_synthetic_es60_raw(
                    fpath,
                    n_pings=450,
                    n_samples=350,
                    start_time_unix=t0 + idx * 450.0,
                    start_lat_deg=56.50 + idx * 0.01,
                    start_lon_deg=-164.50 + idx * 0.015,
                    inject_dither=True,
                    dither_phase_offset=(true_phase + idx * 450) % 2721,
                    seabed_start_depth_m=75.0,
                    seabed_end_depth_m=75.0,
                )
                files.append(fpath)

            res = process_raw_files(files)
            self.assertEqual(len(res.diagnostics), 4)
            for d in res.diagnostics:
                self.assertTrue(d.dither_applied)
                self.assertEqual(d.dither_phase_offset, true_phase)
                self.assertAlmostEqual(d.dither_fitted_half_amp_db, 0.5, delta=0.02)



if __name__ == "__main__":
    unittest.main()
