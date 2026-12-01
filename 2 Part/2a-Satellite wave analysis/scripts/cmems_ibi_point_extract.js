// How the CMEMS values were extracted (run in a browser console, no login needed for the public ARCO store).
// Dataset: IBI_ANALYSISFORECAST_WAV_005_005 / cmems_mod_ibi_wav_anfc_0.027deg_PT1H-i_202411 (geoChunked.zarr)
// Chunks are zarr v2, blosc(lz4, byte-shuffle), int16 with scale_factor 0.01; chunk shape (time 3408, lat 16, lon 16).
// Time index for 2026-04-08 11:00 UTC = 29507 (hours since 2022-11-26 00:00); values at 11:00 and 12:00 interpolated to 11:28.
// Equivalent with the official toolbox (needs a free Copernicus Marine login):
//   copernicusmarine subset -i cmems_mod_ibi_wav_anfc_0.027deg_PT1H-i \
//     -v VHM0 -v VTPK -v VMDR -v VHM0_SW1 -v VMDR_SW1 -v VTM02 \
//     -x -4.80 -X -4.40 -y 48.13 -Y 48.23 -t 2026-04-08T11:00:00 -T 2026-04-08T12:00:00
