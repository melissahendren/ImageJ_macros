# ImageJ macros
For every ColocMask / NonColocMask: find the LIFETIME image of the SAME replicate, then report the MEAN LIFETIME OF EACH ROI in that mask.
Your masks are LABEL MAPS (pixel value = ROI id: 1,2,3,...), not binary, so each label is measured as its own ROI. Binary masks (0/255) are also handled: they are split into connected particles automatically.

Pairing is by KEY (REP | timepoint | image index), because names differ:
mask     : REP1_MFP-DNA 30min -1_ch0_ColocMask.tiff
lifetime : REP1_DNA-MFP-LP FLIM 30min -1_lifetime_ch4.tif
key      : REP1|30min|img1

OUTPUT
ROI_lifetimes.csv      one row per ROI  <-- the main result
Image_summary.csv      one row per mask image (mean of ROI means etc.)
optional  <mask>_x_lifetime.tif   masked lifetime image (background NaN)

RUN: Plugins > New > Macro  ->  paste  ->  Language: IJ1 Macro  ->  Run

