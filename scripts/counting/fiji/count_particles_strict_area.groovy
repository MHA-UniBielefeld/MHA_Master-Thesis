#@ File(label="ND2-Datei") nd2File
#@ File(label="Output-Ordner", style="directory") outDir

#@ Integer(label="Erste Series, 1-basiert", value=1) firstSeries
#@ Integer(label="Letzte Series, 1-basiert, 0 = bis Ende", value=0) lastSeries

#@ Integer(label="Fluoreszenz-Kanal, 1-basiert", value=2) fluoChannel
#@ Integer(label="Z-Slice, 1-basiert", value=1) zSlice

#@ String(label="Rolling ball radius in Pixeln", value="50") rollingBallText
#@ String(label="Median radius in Pixeln, 0 = aus", value="1") medianRadiusText

#@ String(label="Min. Partikelgröße in µm²", value="0.5") minSizeUm2Text
#@ String(label="Max. Partikelgröße in µm²", value="20") maxSizeUm2Text

#@ String(label="Threshold-Methode, nur bei auto/firstFrame", value="Otsu") thresholdMethod
#@ String(label="Threshold-Modus: manual, firstFrame oder autoEach", value="manual") thresholdMode
#@ String(label="Manueller Threshold, nur bei manual", value="25") manualThresholdText

#@ Boolean(label="Watershed verwenden", value=true) useWatershed

#@ Integer(label="Reguläres QC-Bild alle n Zeitpunkte, 0 = aus", value=20) qcEvery
#@ String(label="QC speichern wenn Count kleiner als; -1 = aus", value="1") qcBelowText
#@ String(label="QC speichern wenn Count größer als; -1 = aus", value="500") qcAboveText
#@ Boolean(label="Bei Grenzwert-QC auch Rohbild speichern", value=true) saveTriggeredRaw
#@ Boolean(label="Processed-Graubild als QC speichern", value=true) saveProcessedQC
#@ Boolean(label="Fiji nach Lauf beenden", value=true) exitWhenDone


import ij.IJ
import ij.ImagePlus
import ij.Prefs
import ij.plugin.Duplicator
import ij.measure.ResultsTable
import ij.measure.Measurements
import ij.plugin.filter.ParticleAnalyzer
import ij.process.ImageProcessor

import loci.plugins.BF
import loci.plugins.in.ImporterOptions
import loci.formats.ImageReader


double parseDoubleFlexible(Object value) {
    String s = value.toString().trim()
    s = s.replace(",", ".")
    return Double.parseDouble(s)
}


String safeFileName(String name) {
    return name.replaceAll("[\\\\/:*?\"<>|]", "_")
}


void preprocessImage(ImagePlus img, double rollingBallValue, double medianRadiusValue) {
    IJ.run(img, "Subtract Background...", "rolling=" + rollingBallValue)

    if (medianRadiusValue > 0) {
        IJ.run(img, "Median...", "radius=" + medianRadiusValue)
    }
}


double calculateAutoThreshold(ImagePlus img, String thresholdMethod) {
    IJ.setAutoThreshold(img, thresholdMethod + " dark")
    double thr = img.getProcessor().getMinThreshold()

    if (thr < 0) {
        throw new RuntimeException("Konnte keinen Auto-Threshold berechnen. Threshold=" + thr)
    }

    return thr
}


double[] measureWhiteMask(ImagePlus maskImg, double pixelArea) {
    ImageProcessor ip = maskImg.getProcessor()
    int w = ip.getWidth()
    int h = ip.getHeight()

    long white = 0L
    for (int y = 0; y < h; y++) {
        for (int x = 0; x < w; x++) {
            if (ip.getPixel(x, y) > 0) {
                white++
            }
        }
    }

    double totalPx = (double) w * (double) h
    double whitePx = (double) white
    double whiteUm2 = whitePx * pixelArea
    double frac = whitePx / totalPx

    return [whitePx, whiteUm2, frac, totalPx] as double[]
}


void writeFailure(File outDir, Exception e) {
    try {
        File failFile = new File(outDir.getAbsolutePath(), "RUN_FAILED.err")
        failFile.text = e.toString() + "\n"
        e.getStackTrace().each { st ->
            failFile << st.toString() + "\n"
        }
    } catch (Exception ignored) {
        // Nothing else to do.
    }
}


// ------------------------------------------------------------
// Main script wrapped so that bash can detect failure/success.
// ------------------------------------------------------------

try {

    String path = nd2File.getAbsolutePath()
    String outPath = outDir.getAbsolutePath()

    double rollingBallValue = parseDoubleFlexible(rollingBallText)
    double medianRadiusValue = parseDoubleFlexible(medianRadiusText)

    double minSizeUm2 = parseDoubleFlexible(minSizeUm2Text)
    double maxSizeUm2 = parseDoubleFlexible(maxSizeUm2Text)

    double qcBelowValue = parseDoubleFlexible(qcBelowText)
    double qcAboveValue = parseDoubleFlexible(qcAboveText)

    double manualThresholdValue = parseDoubleFlexible(manualThresholdText)

    thresholdMode = thresholdMode.trim()

    if (!(thresholdMode.equalsIgnoreCase("manual") ||
          thresholdMode.equalsIgnoreCase("firstFrame") ||
          thresholdMode.equalsIgnoreCase("autoEach"))) {
        throw new RuntimeException("Threshold-Modus muss manual, firstFrame oder autoEach sein. Gelesen: " + thresholdMode)
    }

    if (rollingBallValue <= 0) {
        throw new RuntimeException("Rolling ball radius muss > 0 sein. Gelesen: " + rollingBallValue)
    }

    if (medianRadiusValue < 0) {
        throw new RuntimeException("Median radius muss >= 0 sein. Gelesen: " + medianRadiusValue)
    }

    if (minSizeUm2 <= 0) {
        throw new RuntimeException("Min. Partikelgröße muss > 0 sein. Gelesen: " + minSizeUm2)
    }

    if (maxSizeUm2 <= minSizeUm2) {
        throw new RuntimeException("Max. Partikelgröße muss größer als Min. Partikelgröße sein.")
    }

    outDir.mkdirs()

    String endNameForFile = lastSeries <= 0 ? "end" : "" + lastSeries

    File masterCsvFile = new File(
        outPath,
        "fiji_particle_counts_series_" + firstSeries + "_to_" + endNameForFile + ".csv"
    )

    masterCsvFile.text =
        "file,series,timepoint,channel,z,count,qc_reason,threshold_used," +
        "minSize_um2,maxSize_um2,minSize_px2,maxSize_px2,pixelWidth,pixelHeight,unit," +
        "white_px_before_ws,white_um2_before_ws,white_fraction_before_ws," +
        "white_px_after_ws,white_um2_after_ws,white_fraction_after_ws,total_px,image_width_px,image_height_px," +
        "series_folder\n"

    String fileNameCsv = nd2File.getName().replace("\"", "\"\"")

    ImageReader reader = new ImageReader()
    reader.setId(path)
    int nSeries = reader.getSeriesCount()
    reader.close()

    int startSeries = Math.max(1, firstSeries)
    int endSeries = lastSeries <= 0 ? nSeries : Math.min(lastSeries, nSeries)

    println("--------------------------------------------------")
    println("ND2-Datei: " + path)
    println("Output: " + outPath)
    println("Series insgesamt: " + nSeries)
    println("Verarbeite Series: " + startSeries + " bis " + endSeries)
    println("fluoChannel = " + fluoChannel)
    println("zSlice = " + zSlice)
    println("rollingBall = " + rollingBallValue)
    println("medianRadius = " + medianRadiusValue)
    println("minSizeUm2 = " + minSizeUm2)
    println("maxSizeUm2 = " + maxSizeUm2)
    println("thresholdMode = " + thresholdMode)
    println("manualThreshold = " + manualThresholdValue)
    println("useWatershed = " + useWatershed)
    println("qcEvery = " + qcEvery)
    println("qcBelow = " + qcBelowValue)
    println("qcAbove = " + qcAboveValue)
    println("--------------------------------------------------")

    for (int s = startSeries - 1; s <= endSeries - 1; s++) {

        int seriesNumber = s + 1
        String seriesName = String.format("Series_%03d", seriesNumber)

        File seriesDir = new File(outPath, seriesName)
        seriesDir.mkdirs()

        File qcDir = new File(seriesDir.getAbsolutePath(), "QC")
        qcDir.mkdirs()

        File seriesCsvFile = new File(seriesDir.getAbsolutePath(), "counts_" + seriesName + ".csv")
        seriesCsvFile.text =
            "file,series,timepoint,channel,z,count,qc_reason,threshold_used," +
            "minSize_um2,maxSize_um2,minSize_px2,maxSize_px2,pixelWidth,pixelHeight,unit," +
            "white_px_before_ws,white_um2_before_ws,white_fraction_before_ws," +
            "white_px_after_ws,white_um2_after_ws,white_fraction_after_ws,total_px,image_width_px,image_height_px\n"

        println("--------------------------------------------------")
        println("Oeffne " + seriesName + " / insgesamt " + nSeries)
        println("Series-Ordner: " + seriesDir.getAbsolutePath())

        ImporterOptions opts = new ImporterOptions()
        opts.setId(path)
        opts.setOpenAllSeries(false)
        opts.setSeriesOn(s, true)
        opts.setAutoscale(false)
        opts.setColorMode(ImporterOptions.COLOR_MODE_GRAYSCALE)
        opts.setStackFormat(ImporterOptions.VIEW_HYPERSTACK)
        opts.setStackOrder(ImporterOptions.ORDER_XYCZT)

        ImagePlus[] imps = BF.openImagePlus(opts)

        if (imps.length == 0) {
            println("WARNUNG: Keine Daten für " + seriesName)
            continue
        }

        ImagePlus imp = imps[0]

        int[] dims = imp.getDimensions()
        int nC = dims[2]
        int nZ = dims[3]
        int nT = dims[4]

        println(seriesName + ": C=" + nC + ", Z=" + nZ + ", T=" + nT)

        if (fluoChannel > nC) {
            println("WARNUNG: Fluoreszenzkanal " + fluoChannel + " existiert nicht. nC=" + nC)
            imp.close()
            continue
        }

        if (zSlice > nZ) {
            println("WARNUNG: Z-Slice " + zSlice + " existiert nicht. nZ=" + nZ)
            imp.close()
            continue
        }

        def cal = imp.getCalibration()
        double pixelWidth = cal.pixelWidth
        double pixelHeight = cal.pixelHeight
        String unit = cal.getUnit()

        double pixelArea = pixelWidth * pixelHeight

        double minSizePx2 = minSizeUm2 / pixelArea
        double maxSizePx2 = maxSizeUm2 / pixelArea

        println("Kalibrierung " + seriesName + ":")
        println("pixelWidth = " + pixelWidth + " " + unit)
        println("pixelHeight = " + pixelHeight + " " + unit)
        println("minSizeUm2 " + minSizeUm2 + " -> minSizePx2 " + minSizePx2)
        println("maxSizeUm2 " + maxSizeUm2 + " -> maxSizePx2 " + maxSizePx2)

        double fixedThreshold = manualThresholdValue

        if (thresholdMode.equalsIgnoreCase("firstFrame")) {

            ImagePlus ref = new Duplicator().run(
                imp,
                fluoChannel, fluoChannel,
                zSlice, zSlice,
                1, 1
            )

            ref.setTitle("REF_" + seriesName + "_T1_processed")
            preprocessImage(ref, rollingBallValue, medianRadiusValue)
            fixedThreshold = calculateAutoThreshold(ref, thresholdMethod)

            IJ.saveAs(
                ref,
                "Tiff",
                qcDir.getAbsolutePath() + File.separator +
                safeFileName("REF_" + seriesName + "_T1_processed_threshold_" + fixedThreshold + ".tif")
            )

            ref.close()

            println(seriesName + ": fixedThreshold aus T1 = " + fixedThreshold)
        }

        if (thresholdMode.equalsIgnoreCase("manual")) {
            println(seriesName + ": manueller Threshold = " + fixedThreshold)
        }

        for (int t = 1; t <= nT; t++) {

            ImagePlus img = new Duplicator().run(
                imp,
                fluoChannel, fluoChannel,
                zSlice, zSlice,
                t, t
            )

            int imageWidthPx = img.getWidth()
            int imageHeightPx = img.getHeight()

            img.setTitle(seriesName + "_T" + t)

            ImagePlus rawForQC = img.duplicate()
            rawForQC.setTitle("RAW_" + seriesName + "_T" + t)

            preprocessImage(img, rollingBallValue, medianRadiusValue)

            ImagePlus processedForQC = img.duplicate()
            processedForQC.setTitle("PROCESSED_" + seriesName + "_T" + t)

            double thresholdUsed = fixedThreshold

            Prefs.blackBackground = true

            if (thresholdMode.equalsIgnoreCase("autoEach")) {
                thresholdUsed = calculateAutoThreshold(img, thresholdMethod)
            } else {
                img.getProcessor().setThreshold(
                    thresholdUsed,
                    img.getProcessor().getMax(),
                    ImageProcessor.NO_LUT_UPDATE
                )
            }

            IJ.run(img, "Convert to Mask", "")

            double[] whiteBefore = measureWhiteMask(img, pixelArea)

            if (useWatershed) {
                IJ.run(img, "Watershed", "")
            }

            double[] whiteAfter = measureWhiteMask(img, pixelArea)

            img.getProcessor().setThreshold(255, 255, ImageProcessor.NO_LUT_UPDATE)

            ResultsTable rt = new ResultsTable()

            int paOptions = ParticleAnalyzer.SHOW_NONE
            int measurements = Measurements.AREA + Measurements.CENTROID

            ParticleAnalyzer pa = new ParticleAnalyzer(
                paOptions,
                measurements,
                rt,
                minSizePx2,
                maxSizePx2,
                0.00,
                1.00
            )

            boolean ok = pa.analyze(img)
            int count = rt.getCounter()

            boolean regularQC = qcEvery > 0 && (t == 1 || t % qcEvery == 0)
            boolean lowQC = qcBelowValue >= 0 && count < qcBelowValue
            boolean highQC = qcAboveValue >= 0 && count > qcAboveValue

            ArrayList<String> reasons = new ArrayList<String>()

            if (regularQC) reasons.add("regular")
            if (lowQC) reasons.add("low")
            if (highQC) reasons.add("high")

            String qcReason = reasons.size() > 0 ? reasons.join("_") : ""
            qcReason = safeFileName(qcReason)

            if (regularQC || lowQC || highQC) {

                String reasonForName = qcReason
                if (reasonForName == "") reasonForName = "qc"

                String baseName =
                    "QC_" + reasonForName +
                    "_count_" + count +
                    "_S" + seriesNumber +
                    "_T" + t

                baseName = safeFileName(baseName)

                IJ.saveAs(
                    img,
                    "Tiff",
                    qcDir.getAbsolutePath() + File.separator + baseName + "_binary.tif"
                )

                if (saveProcessedQC) {
                    IJ.saveAs(
                        processedForQC,
                        "Tiff",
                        qcDir.getAbsolutePath() + File.separator + baseName + "_processed.tif"
                    )
                }

                if ((lowQC || highQC) && saveTriggeredRaw) {
                    IJ.saveAs(
                        rawForQC,
                        "Tiff",
                        qcDir.getAbsolutePath() + File.separator + baseName + "_raw.tif"
                    )
                }
            }

            String row =
                "\"" + fileNameCsv + "\"," +
                seriesNumber + "," +
                t + "," +
                fluoChannel + "," +
                zSlice + "," +
                count + "," +
                qcReason + "," +
                thresholdUsed + "," +
                minSizeUm2 + "," +
                maxSizeUm2 + "," +
                minSizePx2 + "," +
                maxSizePx2 + "," +
                pixelWidth + "," +
                pixelHeight + "," +
                unit + "," +
                whiteBefore[0] + "," +
                whiteBefore[1] + "," +
                whiteBefore[2] + "," +
                whiteAfter[0] + "," +
                whiteAfter[1] + "," +
                whiteAfter[2] + "," +
                whiteBefore[3] + "," +
                imageWidthPx + "," +
                imageHeightPx

            seriesCsvFile << row + "\n"
            masterCsvFile << row + "," + seriesName + "\n"

            processedForQC.close()
            rawForQC.close()
            img.close()
        }

        imp.close()

        for (int i = 1; i < imps.length; i++) {
            imps[i].close()
        }

        IJ.run("Collect Garbage")
        println(seriesName + " fertig.")
    }

    File sentinel = new File(outPath, "RUN_FINISHED.ok")
    sentinel.text = "Finished at " + new Date().toString() + "\n"

    println("--------------------------------------------------")
    println("Fertig.")
    println("Master-CSV gespeichert unter:")
    println(masterCsvFile.getAbsolutePath())
    println("Sentinel:")
    println(sentinel.getAbsolutePath())
    println("--------------------------------------------------")

    if (exitWhenDone) {
        println("Beende Fiji via System.exit(0).")
        System.exit(0)
    }

} catch (Exception e) {
    e.printStackTrace()
    writeFailure(outDir, e)

    if (exitWhenDone) {
        System.exit(1)
    } else {
        throw e
    }
}
