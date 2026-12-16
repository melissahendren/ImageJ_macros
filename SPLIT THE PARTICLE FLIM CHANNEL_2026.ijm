// Extract 4th channel/frame from FLIM TIFF stacks
// Select input and output folders interactively.
// If the TIFF is a hyperstack with >=4 channels, extracts channel 4.
// Otherwise, if it is a normal stack with >=4 slices, extracts slice/frame 4.

macro "Extract FLIM channel 4" {

    inputDir = getDirectory("Choose folder containing FLIM TIFF files");
    outputDir = getDirectory("Choose output folder for extracted lifetime images");

    setBatchMode(true);

    fileList = getFileList(inputDir);
    processed = 0;
    skipped = 0;

    for (i = 0; i < fileList.length; i++) {

        fileName = fileList[i];
        lowerName = toLowerCase(fileName);

        if (File.isDirectory(inputDir + fileName)) {
            continue;
        }

        if (!(endsWith(lowerName, ".tif") || endsWith(lowerName, ".tiff"))) {
            continue;
        }

        if (indexOf(fileName, "FLIM") == -1) {
            continue;
        }

        open(inputDir + fileName);

        originalTitle = getTitle();
        getDimensions(width, height, channels, slices, frames);
        stackSize = nSlices();

        baseName = removeExtension(fileName);
        outputName = baseName + "_lifetime_ch4.tif";
        outputPath = outputDir + outputName;

        // Case 1: true hyperstack with channels
        if (channels >= 4) {
            run("Duplicate...", "title=Lifetime_ch4 duplicate channels=4");
            saveAs("Tiff", outputPath);
            close();
            selectWindow(originalTitle);
            close();
            processed++;
        }

        // Case 2: normal stack where frame/slice 4 is the lifetime image
        else if (stackSize >= 4) {
            setSlice(4);
            run("Duplicate...", "title=Lifetime_ch4");
            saveAs("Tiff", outputPath);
            close();
            selectWindow(originalTitle);
            close();
            processed++;
        }

        // Case 3: file does not have enough channels/slices
        else {
            print("Skipped: " + fileName + " -- fewer than 4 channels/slices");
            close();
            skipped++;
        }
    }

    setBatchMode(false);

    print("Done.");
    print("Processed files: " + processed);
    print("Skipped files: " + skipped);
}


// Helper function to remove file extension
function removeExtension(name) {
    dot = lastIndexOf(name, ".");
    if (dot == -1) {
        return name;
    } else {
        return substring(name, 0, dot);
    }
}