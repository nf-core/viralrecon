import java.util.zip.GZIPInputStream

class UTILS {

    static Map getVcfVariantCounts(String outdir) {
        def outputPath = new File(outdir).canonicalFile.toPath()
        def variantCounts = new TreeMap<String, Integer>()

        outputPath.toFile().eachFileRecurse { file ->
            if (file.isFile() && (file.name.endsWith('.vcf') || file.name.endsWith('.vcf.gz'))) {
                def relativePath = outputPath.relativize(file.canonicalFile.toPath()).toString().replace(File.separator, '/')
                def variantCount = 0
                def inputStream = file.name.endsWith('.gz')
                    ? new GZIPInputStream(new FileInputStream(file))
                    : new FileInputStream(file)

                inputStream.withReader('UTF-8') { reader ->
                    reader.eachLine { line ->
                        if (!line.isEmpty() && !line.startsWith('#')) {
                            variantCount++
                        }
                    }
                }

                variantCounts[relativePath] = variantCount
            }
        }

        return variantCounts
    }
}
