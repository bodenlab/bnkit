package util;
import com.google.ortools.Loader;
import com.sun.jna.Platform;
import java.io.IOException;
import java.io.InputStream;
import java.net.URI;
import java.net.URISyntaxException;
import java.net.URL;
import java.nio.file.FileAlreadyExistsException;
import java.nio.file.FileSystem;
import java.nio.file.FileSystemAlreadyExistsException;
import java.nio.file.FileSystems;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.Paths;
import java.nio.file.SimpleFileVisitor;
import java.nio.file.StandardCopyOption;
import java.nio.file.attribute.BasicFileAttributes;
import java.util.AbstractMap;
import java.util.Arrays;
import java.util.Collections;
import java.util.List;
import java.util.Map;
import java.util.Properties;

/**
 * Using fix for OR-Tools native library loading issue on macOS architectures.
 * See <a href="https://github.com/google/or-tools/issues/4580">here</a> for details.
 */
public final class CachedOrToolsLoader {
    private static final String RESOURCE_PATH = "ortools-" + Platform.RESOURCE_PREFIX + "/";
    private static final Path CACHE_DIR =
            Paths.get(System.getProperty("java.io.tmpdir"),
                    "ortools-java-cache",
                    ortoolsVersion(),
                    Platform.RESOURCE_PREFIX);
    private static boolean loaded;

    private CachedOrToolsLoader() {}

    public static synchronized void loadNativeLibraries() {
        if (loaded) return;

        try {
            Path nativeDir = ensureNativeLibrariesCached();
            loadFrom(nativeDir);
            loaded = true;
        } catch (IOException | URISyntaxException e) {
            throw new RuntimeException("Failed to load cached OR-Tools native libraries", e);
        }
    }

    private static Path ensureNativeLibrariesCached() throws IOException, URISyntaxException {
        Path completeMarker = CACHE_DIR.resolve(".complete");
        if (Files.exists(completeMarker)) {
            return CACHE_DIR;
        }

        Files.createDirectories(CACHE_DIR);
        extractNativeResources(CACHE_DIR);

        // Clear Gatekeeper quarantine flags specifically on macOS M1 architectures
        if (Platform.isMac()) {
            try {
                Path jniLib = CACHE_DIR.resolve(System.mapLibraryName("jniortools"));
                new ProcessBuilder("codesign", "--force", "--sign", "-", jniLib.toString())
                        .inheritIO()
                        .start()
                        .waitFor();
            } catch (InterruptedException ignored) {
                Thread.currentThread().interrupt();
            }
        }

        Files.writeString(completeMarker, RESOURCE_PATH);
        return CACHE_DIR;
    }

    private static void extractNativeResources(Path targetDir) throws IOException, URISyntaxException {
        URL resourceUrl = Loader.class.getClassLoader().getResource(RESOURCE_PATH);
        if (resourceUrl == null) {
            throw new IOException("Resource not found: " + RESOURCE_PATH);
        }

        URI resourceUri = resourceUrl.toURI();
        FileSystem fileSystem = null;
        boolean closeFileSystem = false;

        try {
            if ("jar".equals(resourceUri.getScheme())) {
                try {
                    fileSystem = FileSystems.newFileSystem(resourceUri, Collections.emptyMap());
                    closeFileSystem = true;
                } catch (FileSystemAlreadyExistsException ignored) {
                    fileSystem = FileSystems.getFileSystem(resourceUri);
                }
                copyDirectory(fileSystem.provider().getPath(resourceUri), targetDir);
            } else {
                copyDirectory(Paths.get(resourceUri), targetDir);
            }
        } finally {
            if (closeFileSystem && fileSystem != null) {
                fileSystem.close();
            }
        }
    }

    private static void copyDirectory(Path sourceDir, Path targetDir) throws IOException {
        Files.walkFileTree(sourceDir, new SimpleFileVisitor<>() {
            @Override
            public java.nio.file.FileVisitResult preVisitDirectory(Path dir, BasicFileAttributes attrs) throws IOException {
                Path target = targetDir.resolve(sourceDir.relativize(dir).toString());
                try {
                    Files.createDirectories(target);
                } catch (FileAlreadyExistsException ignored) {}
                return java.nio.file.FileVisitResult.CONTINUE;
            }

            @Override
            public java.nio.file.FileVisitResult visitFile(Path file, BasicFileAttributes attrs) throws IOException {
                Files.copy(file, targetDir.resolve(sourceDir.relativize(file).toString()), StandardCopyOption.REPLACE_EXISTING);
                return java.nio.file.FileVisitResult.CONTINUE;
            }
        });
    }

    private static void loadFrom(Path nativeDir) {
        if ("win32-x86-64".equals(Platform.RESOURCE_PREFIX)) {
            loadWindowsLibraries(nativeDir);
        } else {
            System.load(nativeDir.resolve(System.mapLibraryName("jniortools")).toAbsolutePath().toString());
        }
    }

    private static void loadWindowsLibraries(Path nativeDir) {
        List<Map.Entry<String, Boolean>> libraries = Arrays.asList(
                new AbstractMap.SimpleEntry<>("zlib1", true),
                new AbstractMap.SimpleEntry<>("bz2", true),
                new AbstractMap.SimpleEntry<>("abseil_dll", true),
                new AbstractMap.SimpleEntry<>("re2", true),
                new AbstractMap.SimpleEntry<>("libutf8_validity", true),
                new AbstractMap.SimpleEntry<>("libprotobuf", true),
                new AbstractMap.SimpleEntry<>("highs", false),
                new AbstractMap.SimpleEntry<>("libscip", false),
                new AbstractMap.SimpleEntry<>("ortools", true),
                new AbstractMap.SimpleEntry<>("jniortools", true));

        for (Map.Entry<String, Boolean> library : libraries) {
            try {
                System.load(nativeDir.resolve(System.mapLibraryName(library.getKey())).toAbsolutePath().toString());
            } catch (UnsatisfiedLinkError e) {
                if (library.getValue()) throw e;
            }
        }
    }

    private static String ortoolsVersion() {
        Properties properties = new Properties();
        try (InputStream stream = Loader.class.getClassLoader()
                .getResourceAsStream("META-INF/maven/com.google.ortools/ortools-java/pom.properties")) {
            if (stream != null) properties.load(stream);
        } catch (IOException ignored) {
            return "unknown";
        }
        return properties.getProperty("version", "unknown");
    }
}