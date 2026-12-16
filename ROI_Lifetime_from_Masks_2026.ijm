// ==========================================================================
//  ROI_Lifetime_from_Masks.ijm                     Fiji / ImageJ 1.53+
//
//  For every ColocMask / NonColocMask: find the LIFETIME image of the SAME
//  replicate, then report the MEAN LIFETIME OF EACH ROI in that mask.
//
//  Your masks are LABEL MAPS (pixel value = ROI id: 1,2,3,...), not binary,
//  so each label is measured as its own ROI. Binary masks (0/255) are also
//  handled: they are split into connected particles automatically.
//
//  Pairing is by KEY (REP | timepoint | image index), because names differ:
//      mask     : REP1_MFP-DNA 30min -1_ch0_ColocMask.tiff
//      lifetime : REP1_DNA-MFP-LP FLIM 30min -1_lifetime_ch4.tif
//      key      : REP1|30min|img1
//
//  OUTPUT
//    ROI_lifetimes.csv      one row per ROI  <-- the main result
//    Image_summary.csv      one row per mask image (mean of ROI means etc.)
//    optional  <mask>_x_lifetime.tif   masked lifetime image (background NaN)
//
//  RUN: Plugins > New > Macro  ->  paste  ->  Language: IJ1 Macro  ->  Run
// ==========================================================================

requires("1.53t");

maskDir = getDirectory("1/3  MASK folder (Coloc + NonColoc)");
lifeDir = getDirectory("2/3  LIFETIME (FLIM) folder");
outDir  = getDirectory("3/3  OUTPUT folder");

Dialog.create("ROI lifetime extraction");
Dialog.addNumber("Scale factor (raw value x factor = lifetime unit)", 1);
Dialog.addString("Lifetime unit name", "raw");
Dialog.addNumber("Min ROI size (pixels, smaller ROIs are skipped)", 3);
Dialog.addCheckbox("Ignore lifetime == 0 pixels inside ROI (undefined fit)", true);
Dialog.addCheckbox("Also save masked lifetime images (mask x lifetime)", true);
Dialog.addCheckbox("Save ROIs as .zip RoiSet per image", false);
Dialog.addCheckbox("DRY RUN (only list the file pairing)", false);
Dialog.show();
scaleF   = Dialog.getNumber();
unitName = Dialog.getString();
minSize  = Dialog.getNumber();
dropZero = Dialog.getCheckbox();
saveImg  = Dialog.getCheckbox();
saveRois = Dialog.getCheckbox();
dryRun   = Dialog.getCheckbox();

setBatchMode(true);
print("\\Clear");
close("*");
roiManager("reset");
run("Set Measurements...", "area mean standard modal min median redirect=None decimal=4");

// ---- result tables ----
Table.create("ROI_lifetimes");
Table.create("Image_summary");
rRoi = 0; rImg = 0;

// ---------------- index lifetime folder ----------------
lifeList = getFileList(lifeDir);
lifeName = newArray(0);
lifeKey  = newArray(0);
for (i = 0; i < lifeList.length; i++) {
    n = lifeList[i];
    if (!isTiff(n)) continue;
    k = keyOf(n, "life");
    if (k == "") { print("? unparsable lifetime name: " + n); continue; }
    lifeName = Array.concat(lifeName, n);
    lifeKey  = Array.concat(lifeKey,  k);
}
print("Lifetime images indexed: " + lifeName.length);

// duplicate-key warning
for (i = 0; i < lifeKey.length; i++)
    for (j = i+1; j < lifeKey.length; j++)
        if (lifeKey[i] == lifeKey[j]) print("!! DUPLICATE lifetime key " + lifeKey[i] + " : " + lifeName[i] + " / " + lifeName[j]);
print("");

// ---------------- loop over masks ----------------
maskList = getFileList(maskDir);
nDone = 0; nMiss = 0;

for (i = 0; i < maskList.length; i++) {
    mName = maskList[i];
    if (!isTiff(mName)) continue;
    if (indexOf(mName, "Mask") < 0) continue;

    if (indexOf(mName, "NonColoc") >= 0) mType = "NonColoc"; else mType = "Coloc";

    mKey = keyOf(mName, "mask");
    if (mKey == "") { print("? unparsable mask name: " + mName); nMiss++; continue; }

    hit = -1;
    for (j = 0; j < lifeKey.length; j++) if (lifeKey[j] == mKey) { hit = j; j = lifeKey.length; }
    if (hit < 0) { print("NO LIFETIME MATCH [" + mKey + "]  " + mName); nMiss++; continue; }

    print(mKey + "  " + mType + "  <-  " + lifeName[hit]);
    if (dryRun) { nDone++; continue; }

    // ---------------- open ----------------
    open(maskDir + mName);         rename("MASK"); maskID = getImageID();
    open(lifeDir + lifeName[hit]); rename("LIFE"); lifeID = getImageID();

    selectImage(maskID); getDimensions(wM, hM, cM, sM, fM); run("Select None"); resetThreshold();
    selectImage(lifeID); getDimensions(wL, hL, cL, sL, fL); run("Select None"); resetThreshold();
    if (wM != wL || hM != hL) {
        print("!! SIZE MISMATCH " + wM + "x" + hM + " vs " + wL + "x" + hL + "  -> skipped");
        close("MASK"); close("LIFE"); nMiss++; continue;
    }
    selectImage(lifeID); run("32-bit");     // so NaN is possible, no clipping

    // ---------------- is the mask labelled or binary? ----------------
    selectImage(maskID);
    getStatistics(dA, dMean, dMin, mMax, dSD);
    nLab = floor(mMax + 0.5);
    isBinary = (nLab <= 1) || (mMax == 255) || (mMax == 65535);
    if (isBinary) modeTxt = "binary->particles"; else modeTxt = "labels 1.." + nLab;

    // ---------------- build the ROI list ----------------
    roiManager("reset");
    if (isBinary) {
        selectImage(maskID);
        setThreshold(1, 1e30);
        run("Analyze Particles...", "size=" + minSize + "-Infinity pixel exclude=false add");
    } else {
        selectImage(maskID);
        for (lab = 1; lab <= nLab; lab++) {
            setThreshold(lab - 0.5, lab + 0.5);
            run("Create Selection");
            if (selectionType() >= 0) {
                if (getValue("selection.size") != 0 || true) {
                    roiManager("add");
                    roiManager("select", roiManager("count") - 1);
                    roiManager("rename", "ROI_" + lab);
                }
            }
            selectImage(maskID); run("Select None");
        }
        resetThreshold();
    }
    nRoi = roiManager("count");

    // ---------------- measure each ROI on the LIFETIME image ----------------
    sumMeans = 0; nUsed = 0; totalPix = 0;
    for (r = 0; r < nRoi; r++) {
        selectImage(lifeID);
        roiManager("select", r);
        nPix = getValue("Area");                       // pixel units (uncalibrated)
        if (nPix < minSize) { continue; }

        // pull the pixel values of this ROI
        Roi.getContainedPoints(px, py);
        v = newArray(0);
        nZero = 0;
        for (p = 0; p < px.length; p++) {
            val = getPixel(px[p], py[p]);
            if (val == 0 && dropZero) { nZero++; continue; }
            if (isNaN(val)) { nZero++; continue; }
            v = Array.concat(v, val * scaleF);
        }
        if (v.length == 0) continue;

        Array.getStatistics(v, vMin, vMax, vMean, vSD);
        vs = Array.copy(v); Array.sort(vs);
        if (vs.length % 2 == 1) vMed = vs[floor(vs.length/2)];
        else vMed = (vs[vs.length/2 - 1] + vs[vs.length/2]) / 2;

        selectWindow("ROI_lifetimes");
        Table.set("Mask_file",     rRoi, mName);
        Table.set("Lifetime_file", rRoi, lifeName[hit]);
        Table.set("Key",           rRoi, mKey);
        Table.set("Mask_type",     rRoi, mType);
        Table.set("REP",           rRoi, parseInt(repOf(mName)));
        Table.set("Time_min",      rRoi, parseInt(timeOf(mName)));
        Table.set("Image_idx",     rRoi, parseInt(idxOf(mName, "mask")));
        Table.set("ROI_id",        rRoi, r + 1);
        Table.set("ROI_label",     rRoi, Roi.getName);
        Table.set("N_pixels",      rRoi, v.length);
        Table.set("N_excluded",    rRoi, nZero);
        Table.set("Mean_"   + unitName, rRoi, vMean);
        Table.set("Median_" + unitName, rRoi, vMed);
        Table.set("SD_"     + unitName, rRoi, vSD);
        Table.set("Min_"    + unitName, rRoi, vMin);
        Table.set("Max_"    + unitName, rRoi, vMax);
        rRoi++;

        sumMeans += vMean; nUsed++; totalPix += v.length;
    }
    Table.update("ROI_lifetimes");

    // ---------------- per-image summary ----------------
    selectWindow("Image_summary");
    Table.set("Mask_file",     rImg, mName);
    Table.set("Lifetime_file", rImg, lifeName[hit]);
    Table.set("Key",           rImg, mKey);
    Table.set("Mask_type",     rImg, mType);
    Table.set("REP",           rImg, parseInt(repOf(mName)));
    Table.set("Time_min",      rImg, parseInt(timeOf(mName)));
    Table.set("Image_idx",     rImg, parseInt(idxOf(mName, "mask")));
    Table.set("Mask_mode",     rImg, modeTxt);
    Table.set("N_ROIs",        rImg, nUsed);
    Table.set("Total_pixels",  rImg, totalPix);
    if (nUsed > 0) Table.set("MeanOfROImeans_" + unitName, rImg, sumMeans / nUsed);
    else           Table.set("MeanOfROImeans_" + unitName, rImg, NaN);
    rImg++;
    Table.update("Image_summary");

    if (saveRois && nRoi > 0) roiManager("save", outDir + stripExt(mName) + "_RoiSet.zip");

    // ---------------- optional masked lifetime image ----------------
    if (saveImg) {
        selectImage(maskID); run("Select None");
        run("Duplicate...", "title=BIN");
        setThreshold(1, 1e30);
        run("Convert to Mask");
        run("Divide...", "value=255");            // -> 0 / 1
        run("32-bit");
        imageCalculator("Multiply create 32-bit", "LIFE", "BIN");
        selectWindow("Result of LIFE");
        if (scaleF != 1) run("Multiply...", "value=" + scaleF);
        setThreshold(1e-12, 1e30);
        run("NaN Background");
        resetThreshold(); resetMinAndMax();
        saveAs("Tiff", outDir + stripExt(mName) + "_x_lifetime.tif");
        close();
        close("BIN");
    }

    roiManager("reset");
    close("MASK"); close("LIFE");
    nDone++;
}
setBatchMode(false);

if (!dryRun) {
    selectWindow("ROI_lifetimes");  Table.save(outDir + "ROI_lifetimes.csv");
    selectWindow("Image_summary");  Table.save(outDir + "Image_summary.csv");
}
print("");
print("--------------------------------------------------");
print("Mask images processed : " + nDone);
print("Unmatched / skipped   : " + nMiss);
print("ROIs measured         : " + rRoi);
print("Saved to              : " + outDir);

// ======================= helpers =======================
function isTiff(n) { ln = toLowerCase(n); return (endsWith(ln, ".tif") || endsWith(ln, ".tiff")); }
function stripExt(n) { return replace(n, "\\.tiff?$", ""); }
function repOf(n)  { if (!matches(n, ".*REP[0-9]+.*")) return ""; return replace(n, ".*REP([0-9]+).*", "$1"); }
function timeOf(n) { if (!matches(n, ".*[0-9]+ *min.*")) return ""; return replace(n, ".*?([0-9]+) *min.*", "$1"); }
function idxOf(n, kind) {
    if (kind == "mask") {
        if (matches(n, ".*-[0-9]+_ch[0-9]+.*")) return replace(n, ".*-([0-9]+)_ch[0-9]+.*", "$1");
        if (matches(n, ".*-[0-9]+_.*Mask.*"))   return replace(n, ".*-([0-9]+)_.*Mask.*", "$1");
    } else {
        if (matches(n, ".*-[0-9]+_lifetime.*")) return replace(n, ".*-([0-9]+)_lifetime.*", "$1");
        if (matches(n, ".*-[0-9]+_.*"))         return replace(n, ".*-([0-9]+)_.*", "$1");
    }
    return "";
}
function keyOf(n, kind) {
    r = repOf(n); t = timeOf(n); x = idxOf(n, kind);
    if (r == "" || t == "" || x == "") return "";
    return "REP" + r + "|" + t + "min|img" + x;
}
