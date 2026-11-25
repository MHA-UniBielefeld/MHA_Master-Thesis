#@ File(label="ND2-Datei") nd2File
#@ File(label="Output-Ordner", style="directory") outDir

#@ Integer(label="Erste Series, 1-basiert", value=1) firstSeries
#@ Integer(label="Letzte Series, 1-basiert, 0 = bis Ende", value=0) lastSeries
#@ Integer(label="Letzte Silica-Series", value=63) lastSilicaSeries

#@ Integer(label="Target channel, 1-basiert", value=2) targetChannel

#@ String(label="Silica LoG radius [µm]", value="0.8") silicaRadiusText
#@ String(label="Silica quality threshold", value="1.5") silicaThresholdText
#@ Boolean(label="Silica median filter", value=true) silicaMedian

#@ String(label="PET LoG radius [µm]", value="0.8") petRadiusText
#@ String(label="PET quality threshold", value="15") petThresholdText
#@ Boolean(label="PET median filter", value=true) petMedian

#@ Boolean(label="Subpixel localization", value=true) doSubpixel
#@ String(label="Fallback frame interval [s], falls Metadata fehlt", value="10800") fallbackDtText
#@ Boolean(label="Spot-Einzeldaten speichern", value=true) saveSpotLevel


import ij.ImagePlus
import ij.IJ

import loci.plugins.BF
import loci.plugins.in.ImporterOptions
import loci.formats.ImageReader

import fiji.plugin.trackmate.Model
import fiji.plugin.trackmate.Settings
import fiji.plugin.trackmate.TrackMate
import fiji.plugin.trackmate.Logger
import fiji.plugin.trackmate.Spot
import fiji.plugin.trackmate.detection.LogDetectorFactory


double parseDoubleFlexible(Object value) {
    String s = value.toString().trim().replace(",", ".")
    return Double.parseDouble(s)
}


String csvEscape(String s) {
    if (s == null) return ""
    return "\"" + s.replace("\"", "\"\"") + "\""
}


double safeFeature(Spot spot, String key) {
    Double v = spot.getFeature(key)
    return v == null ? Double.NaN : v.doubleValue()
}


String fmt(double x) {
    if (Double.isNaN(x)) return ""
    if (Double.isInfinite(x)) return ""
    return Double.toString(x)
}


// ============================================================
// Parameter
// ============================================================

double silicaRadius = parseDoubleFlexible(silicaRadiusText)
double silicaThreshold = parseDoubleFlexible(silicaThresholdText)

double petRadius = parseDoubleFlexible(petRadiusText)
double petThreshold = parseDoubleFlexible(petThresholdText)

double fallbackDt = parseDoubleFlexible(fallbackDtText)

if (silicaRadius <= 0 || petRadius <= 0) {
    throw new RuntimeException("LoG radius muss > 0 sein.")
}

if (silicaThreshold < 0 || petThreshold < 0) {
    throw new RuntimeException("Quality threshold muss >= 0 sein.")
}

if (fallbackDt <= 0) {
    throw new RuntimeException("Fallback frame interval muss > 0 sein.")
}


// ============================================================
// ND2 prüfen
// ============================================================

String path = nd2File.getAbsolutePath()

ImageReader reader = new ImageReader()
reader.setId(path)
int nSeries = reader.getSeriesCount()
reader.close()

int sStart = Math.max(1, firstSeries)
int sEnd = lastSeries <= 0 ? nSeries : Math.min(lastSeries, nSeries)

if (sStart > sEnd) {
    throw new RuntimeException("Ungültiger Series-Bereich.")
}


// ============================================================
// Output
// ============================================================

outDir.mkdirs()

File countsCsv = new File(outDir, "trackmate_spot_counts.csv")
File spotsCsv = new File(outDir, "trackmate_spots.csv")
File paramsTxt = new File(outDir, "trackmate_parameters.txt")
File errorLog = new File(outDir, "trackmate_errors.txt")

String fileName = nd2File.getName()

countsCsv.text =
    "file,series,particle_type,frame,time_h,count," +
    "threshold,radius_um,median_filter,subpixel,target_channel,dt_s\n"

if (saveSpotLevel) {
    spotsCsv.text =
        "file,series,particle_type,frame,time_h,spot_id," +
        "x_um,y_um,z_um,radius_um,quality,threshold_used\n"
}

paramsTxt.text =
    "ND2=" + path + "\n" +
    "series=" + sStart + "-" + sEnd + "\n" +
    "lastSilicaSeries=" + lastSilicaSeries + "\n" +
    "targetChannel=" + targetChannel + "\n" +
    "Silica radius_um=" + silicaRadius + "\n" +
    "Silica threshold=" + silicaThreshold + "\n" +
    "Silica median=" + silicaMedian + "\n" +
    "PET radius_um=" + petRadius + "\n" +
    "PET threshold=" + petThreshold + "\n" +
    "PET median=" + petMedian + "\n" +
    "subpixel=" + doSubpixel + "\n" +
    "fallback_dt_s=" + fallbackDt + "\n"

errorLog.text = ""


// ============================================================
// Batch
// ============================================================

println("")
println("====================================================")
println("TrackMate LoG Batch-Auswertung")
println("====================================================")
println("ND2: " + path)
println("Series: " + sStart + " bis " + sEnd)
println("Silica: Series <= " + lastSilicaSeries +
        " | radius=" + silicaRadius +
        " µm | threshold=" + silicaThreshold +
        " | median=" + silicaMedian)
println("PET: Series > " + lastSilicaSeries +
        " | radius=" + petRadius +
        " µm | threshold=" + petThreshold +
        " | median=" + petMedian)
println("====================================================")
println("")


for (int seriesNumber = sStart; seriesNumber <= sEnd; seriesNumber++) {

    ImagePlus imp = null
    ImagePlus[] imps = null

    try {

        String particleType =
            seriesNumber <= lastSilicaSeries ? "Silica" : "PET"

        double radius =
            particleType == "Silica" ? silicaRadius : petRadius

        double threshold =
            particleType == "Silica" ? silicaThreshold : petThreshold

        boolean medianFilter =
            particleType == "Silica" ? silicaMedian : petMedian


        println(
            "Series " + seriesNumber + "/" + sEnd +
            " (" + particleType + ")" +
            " | r=" + radius +
            " | thr=" + threshold
        )


        // ----------------------------------------------------
        // Nur diese Series via Bio-Formats öffnen.
        // ----------------------------------------------------

        ImporterOptions opts = new ImporterOptions()

        opts.setId(path)
        opts.setOpenAllSeries(false)
        opts.setSeriesOn(seriesNumber - 1, true)
        opts.setAutoscale(false)
        opts.setColorMode(ImporterOptions.COLOR_MODE_GRAYSCALE)
        opts.setStackFormat(ImporterOptions.VIEW_HYPERSTACK)
        opts.setStackOrder(ImporterOptions.ORDER_XYCZT)

        imps = BF.openImagePlus(opts)

        if (imps == null || imps.length == 0) {
            throw new RuntimeException("Bio-Formats lieferte kein Bild.")
        }

        imp = imps[0]

        int[] dims = imp.getDimensions()
        int nC = dims[2]
        int nZ = dims[3]
        int nT = dims[4]

        if (targetChannel < 1 || targetChannel > nC) {
            throw new RuntimeException(
                "Target channel " + targetChannel +
                " existiert nicht; nC=" + nC
            )
        }


        // ----------------------------------------------------
        // Zeitintervall.
        // ----------------------------------------------------

        double dt = imp.getCalibration().frameInterval

        if (!(dt > 0) || Double.isNaN(dt) || Double.isInfinite(dt)) {
            dt = fallbackDt
        }


        // ----------------------------------------------------
        // TrackMate: nur Detektion, KEIN Tracking.
        // ----------------------------------------------------

        Model model = new Model()

        // Etwas Log ist hilfreich, aber wir vermeiden GUI-Tracking.
        model.setLogger(Logger.IJ_LOGGER)

        Settings settings = new Settings(imp)

        settings.detectorFactory = new LogDetectorFactory()
        settings.detectorSettings =
            settings.detectorFactory.getDefaultSettings()

        settings.detectorSettings["TARGET_CHANNEL"] =
            Integer.valueOf(targetChannel)

        settings.detectorSettings["RADIUS"] =
            Double.valueOf(radius)

        settings.detectorSettings["THRESHOLD"] =
            Double.valueOf(threshold)

        settings.detectorSettings["DO_SUBPIXEL_LOCALIZATION"] =
            Boolean.valueOf(doSubpixel)

        settings.detectorSettings["DO_MEDIAN_FILTERING"] =
            Boolean.valueOf(medianFilter)


        TrackMate trackmate =
            new TrackMate(model, settings)

        if (!trackmate.execDetection()) {
            throw new RuntimeException(
                "TrackMate detection failed: " +
                trackmate.getErrorMessage()
            )
        }


        def spotCollection = model.getSpots()


        // ----------------------------------------------------
        // Pro Frame zählen.
        // ----------------------------------------------------

        for (int frame = 0; frame < nT; frame++) {

            int count = 0
            double timeH = frame * dt / 3600.0

            def iterable =
                spotCollection.iterable(frame, false)

            if (iterable != null) {

                for (Spot spot : iterable) {

                    count++

                    if (saveSpotLevel) {

                        long sid = spot.ID()

                        double x =
                            safeFeature(
                                spot,
                                Spot.POSITION_X
                            )

                        double y =
                            safeFeature(
                                spot,
                                Spot.POSITION_Y
                            )

                        double z =
                            safeFeature(
                                spot,
                                Spot.POSITION_Z
                            )

                        double r =
                            safeFeature(
                                spot,
                                Spot.RADIUS
                            )

                        double q =
                            safeFeature(
                                spot,
                                Spot.QUALITY
                            )

                        spotsCsv <<
                            csvEscape(fileName) + "," +
                            seriesNumber + "," +
                            particleType + "," +
                            (frame + 1) + "," +
                            fmt(timeH) + "," +
                            sid + "," +
                            fmt(x) + "," +
                            fmt(y) + "," +
                            fmt(z) + "," +
                            fmt(r) + "," +
                            fmt(q) + "," +
                            fmt(threshold) + "\n"
                    }
                }
            }


            countsCsv <<
                csvEscape(fileName) + "," +
                seriesNumber + "," +
                particleType + "," +
                (frame + 1) + "," +
                fmt(timeH) + "," +
                count + "," +
                fmt(threshold) + "," +
                fmt(radius) + "," +
                medianFilter + "," +
                doSubpixel + "," +
                targetChannel + "," +
                fmt(dt) + "\n"
        }


        println(
            "  -> " + nT +
            " Frames fertig."
        )

    } catch (Exception e) {

        String msg =
            "Series " + seriesNumber +
            ": " + e.toString()

        println("FEHLER: " + msg)
        errorLog << msg + "\n"

        e.getStackTrace().each { st ->
            errorLog << "  " + st.toString() + "\n"
        }

    } finally {

        if (imp != null) {
            try { imp.close() } catch (Exception ignored) {}
        }

        if (imps != null) {
            for (int i = 1; i < imps.length; i++) {
                try { imps[i].close() } catch (Exception ignored) {}
            }
        }

        IJ.run("Collect Garbage")
    }
}


File sentinel =
    new File(
        outDir,
        "TRACKMATE_BATCH_FINISHED.ok"
    )

sentinel.text =
    "Finished: " +
    new Date().toString() + "\n"


println("")
println("====================================================")
println("FERTIG")
println("====================================================")
println("Counts:")
println(countsCsv.getAbsolutePath())

if (saveSpotLevel) {
    println("Spots:")
    println(spotsCsv.getAbsolutePath())
}

println("Parameter:")
println(paramsTxt.getAbsolutePath())
println("Fehlerlog:")
println(errorLog.getAbsolutePath())
println("====================================================")
