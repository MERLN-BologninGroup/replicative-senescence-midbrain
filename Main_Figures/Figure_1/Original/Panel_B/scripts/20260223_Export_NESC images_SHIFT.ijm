macro "Batch ND2 Processing - Composite Mode" {

    requires("1.53");

    inputDir = getDirectory("Choose folder with ND2 files");
    outputDir = inputDir + "Processed/";
    File.makeDirectory(outputDir);

    fileList = getFileList(inputDir);
	Array.sort(fileList);

    // ---------------- USER SETTINGS ----------------
    defaultZ = 13;
    roiSize = 600;
    //rollingBall = 50;
    //outlierRadius = 2;
    //outlierThreshold = 50;
    // ------------------------------------------------

    firstImage = true;
    storedMin = newArray();
    storedMax = newArray();

    for (i = 0; i < fileList.length; i++) {

        if (endsWith(fileList[i], ".nd2")) {

            print("Processing: " + fileList[i]);
     run("Bio-Formats Importer", 
                "open=[" + inputDir + fileList[i] + "] autoscale color_mode=Default view=Hyperstack stack_order=XYCZT windowless");





          //  run("8-bit");
Stack.setChannel(1);
            run("Enhance Contrast", "saturated=0.35 normalize stack");
Stack.setChannel(2);            
            run("Enhance Contrast", "saturated=0.35 normalize stack");            
Stack.setChannel(3);
            run("Enhance Contrast", "saturated=0.35 normalize stack");
Stack.setChannel(4);
            run("Enhance Contrast", "saturated=0.35 normalize stack");

            Stack.setSlice(defaultZ);
            makeRectangle(100, 100, roiSize, roiSize);
            Property.set("CompositeProjection", "Sum");
Stack.setDisplayMode("composite");
            waitForUser("Move 600x600 ROI and select Z.\nPress OK.");

Stack.getPosition(channel, selectedZ, frame);


        //    run("Crop");
    run("Duplicate...", "duplicate slices="+selectedZ);
     //   run("Duplicate...", "duplicate slices="+13);
        
            // -------- Image Processing (all channels) --------
            //run("Subtract Background...", "rolling=" + rollingBall + " sliding stack");
            //run("Remove Outliers...", "radius=" + outlierRadius + 
                                      //" threshold=" + outlierThreshold + 
                                      //" which=Bright stack");
          //  run("Unsharp Mask...", "radius=1 mask=0.60 stack");
            //run("Unsharp Mask...", "radius=1 mask=0.60 stack");
            //run("Enhance Contrast", "saturated=0.35 normalize stack");



// --------------------------------------------------
// Shift channels 2 and 3 by +5px X and +5px Y
// --------------------------------------------------

dx = 0;
dy = -5;

Stack.getDimensions(w, h, channels, slices, frames);
tit1 = getTitle();

run("Split Channels");

//if (channels >= 2) {
    //selectImage("C2-"+tit1);
    //run("Translate...", "x=0 y=5 interpolation=None stack");
//}

//if (channels >= 3) {
    //selectImage("C3-"+tit1);
    //run("Translate...", "x=0 y=5 interpolation=None stack");
//}

//if (channels >= 4) {
    //selectImage("C4-"+tit1);
    //run("Translate...", "x=0 y=-5 interpolation=None stack");
//}

// Merge back into composite
mergeString = "";
for (c=1; c<=channels; c++) {
    mergeString += "c"+c+"=[C"+c+"-"+tit1+"] ";
    
    
}

run("Merge Channels...", mergeString + " create");
//run("Close All"); // optional: close the split channels if needed






            // -------- Set Default Channel Colors --------
            Stack.getDimensions(w, h, channels, slices, frames);

            if (channels >= 1) { Stack.setChannel(1); run("Grays"); }
            if (channels >= 2) { Stack.setChannel(2); run("Green"); }
            if (channels >= 3) { Stack.setChannel(3); run("Red"); }
            if (channels >= 4) { Stack.setChannel(4); run("Cyan"); }

            // -------- Brightness / Contrast --------
            if (firstImage) {

                waitForUser("Adjust Brightness/Contrast for ALL channels.\nPress OK.");

                storedMin = newArray(channels);
                storedMax = newArray(channels);

                for (c = 1; c <= channels; c++) {
                    Stack.setChannel(c);
                    getMinAndMax(min, max);
                    storedMin[c-1] = min;
                    storedMax[c-1] = max;
                }

                firstImage = false;

            } else {

                for (c = 1; c <= channels; c++) {
                    Stack.setChannel(c);
                    setMinAndMax(storedMin[c-1], storedMax[c-1]);
                }
            }

            // ====================================================
            //            EXPORT ALL CHANNEL COMBINATIONS
            // ====================================================

       //     baseName = File.nameWithoutExtension(fileList[i]);
            maxComb = pow(2, channels);

            for (mask = 1; mask < maxComb; mask++) {

                activeString = "";
                nameString = "";

                for (c = 0; c < channels; c++) {

                    bit = floor(mask / pow(2, c)) % 2;

                    if (bit == 1) {
                        activeString = activeString + "1";

                        if (nameString == "")
                            nameString = "C" + (c+1);
                        else
                            nameString = nameString + "_C" + (c+1);

                    } else {
                        activeString = activeString + "0";
                    }
                }

                // Activate selected channels
                Stack.setActiveChannels(activeString);

                // Flatten visible composite
                run("Flatten");
		title = getTitle();
                saveAs("PNG", outputDir + title + "_" + nameString + ".png");

                close(); // close flattened image
            }

            run("Close All");
        }
    }

    print("Batch processing finished.");
}