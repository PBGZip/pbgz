/*
 * main.cpp - Source file for pbgz project
 * Copyright (C) 2025 PBGZip
 *
 * SPDX-License-Identifier: LicenseRef-MITNC-1.0
 *
 * Licensed under the MIT + NO CLAUDE License (MITNC-1.0).
 * See the LICENSE file in the project root for the full license
 * text, including Section 2 (NO CLAUDE EXCLUSION).
 */

#include <getopt.h>
#include <cerrno>
#include <cstdlib>
#include <filesystem>

#include "log/logger.h"
#include "pbgz_engine.h"
#include "pbgz_types.h"
#include "pbgz_manager.h"
#include "block_wrapper.h"
#include "utils/path_util.h"
#include "utils/memory_util.h"
#include "config_manager.h"
#include "decompress_engine.h"
#include "compress_engine.h"
#include "index_engine.h"
#include "sort_engine.h"
#include "stat_engine.h"


/*
 * Parse an option argument as a decimal integer in [lo, hi].
 *
 * strtol/atoi alone are not enough here: atoi("5x") silently yields 5, and the level
 * fields of PbgzParameter are uint8_t, so e.g. "-l 265" would wrap to 9 and pass a
 * range check applied after the cast. Requiring the whole string to be a number and
 * checking the range on the long value rejects both.
 */
static bool parseBoundedInt(const char* optName, const char* arg, int lo, int hi, int& out)
{
    if (arg == nullptr || *arg == '\0') {
        fprintf(stderr, "Error: %s requires an integer in %d..%d.\n", optName, lo, hi);
        return false;
    }

    errno = 0;
    char* end = nullptr;
    const long value = strtol(arg, &end, 10);
    if (errno == ERANGE || end == arg || end == nullptr || *end != '\0' ||
        value < (long)lo || value > (long)hi) {
        fprintf(stderr, "Error: invalid value '%s' for %s: expected an integer in %d..%d.\n",
                arg, optName, lo, hi);
        return false;
    }

    out = static_cast<int>(value);
    return true;
}

typedef struct
{
    char argShort;
    std::string argLong;
    int hasFlag;
    std::string argDescribe;
} Arg;

typedef std::vector<Arg> PbgzArg;

static PbgzArg pbgzArgs =
{
    {'z', "gz", no_argument, "decompress to gz format"},
    {'b', "bam", no_argument, "convert output to BAM format"},
    {'o', "outfile", required_argument, "<outfile> specify output filename for compress/decompress, - means output to pipe"},
    {'O', "outdir", required_argument, "<outdir> specify output directory for compress/decompress"},
    {'f', "force", no_argument, "force overwrite of output file. use for compress/decompress"},
    {'r', "reference", required_argument, "<FASTA> specify reference gene file (it's not Mandatory). use for compress/decompress"},
    {'N', "ni", required_argument, "<NI> use an index built by 'pbgz makeref' instead of re-reading the FASTA (default: sibling <reference>.ni if present). -r is still required and decides which reference is used"},
    {'n', "refunpack", no_argument, "unpack reference to pbgz file, so reference gene is needed when decompress"},
    {'t', "threads", required_argument, "<1-1024> specify number of threads, default is CPUS. use for compress/decompress"},
    {'l', "level", required_argument, "<1-9> specify compress level, default is 5, 1 is fast, 9 is best"},
    {'e', "remove", no_argument, "if compress succeed, will remove origin file, else this option is invalid. use for compress"},
    {'h', "help",  no_argument, "show help"},
    {'g', "loglevel", required_argument, "<1-6> sepcify log level, default 6. debug(1), info(2), warning(3), error(4), fatal(5), off(6)"},
    {'G', "logfile", required_argument, "sepcify log file"},
    {'p', "position", required_argument, "sepecify the reference gene posision"},
    {'i', "index", no_argument, "make index"},
    {'s', "stat", no_argument, "show statistics data"},
    {'B', "blocks", no_argument, "show per-block detail instead of the aggregated data-series table"},
    {'v', "verbose", no_argument, "show codec selection per field and compression speed (MB/s)"},
    {'m', "mode", required_argument, "<archive|fast> compression mode. archive: highest ratio, textual BAM/SAM path (default); fast: structured column path for BAM, quicker but slightly larger. use for compress"},
};

/* A sibling NI index is eligible for implicit selection only when it is a readable regular
   file; an explicit -N path keeps its own existence/error handling. */
static std::string findSiblingNiIndex(const std::string& referencePath)
{
    if (referencePath.empty()) {
        return std::string();
    }
    const std::string candidate = referencePath + ".ni";
    if (PathUtil::isFile(candidate) && PathUtil::fileReadble(candidate)) {
        return candidate;
    }
    return std::string();
}

class CommandProc {
protected:
    PbgzParameter parameter;
    PbgzEngine* engine;

public:
    CommandProc(PbgzParameter& para) {
        parameter = para;
        engine = nullptr;
    }

    virtual ~CommandProc() {
        MemoryUtil::safeDeleteClass(engine);
    }

    int32_t reconstruct() {
        if (0 != reconstructPorc()) {
            return -1;
        }

        return afterConstructProc();
    }

    virtual int32_t reconstructPorc() {
        if (parameter.inputFile.empty()) {
            parameter.inputFile = STDIN;
        }
        if ("-" == parameter.outputFile ) {
            parameter.outputFile = STDOUT;
        }
        parameter.inputFile = PathUtil::getAbsPath(parameter.inputFile);

        if (!parameter.outputDir.empty() && !parameter.outputFile.empty()) {  // Output directory and file specified simultaneously
            fprintf(stderr, "Output directory and filename cannot be specified simultaneously.\n");
            return -1;
        } else if(!parameter.outputDir.empty()) {   // Only output directory specified
            if (parameter.inputFile == STDIN) {
                fprintf(stderr, "Specify an output filename, or do not specify both the filename and the directory.\n");
                return -1;
            } else {
                // Output filename is input filename with suffix (.pbgz)
                std::string inFileName = PathUtil::getFileName(parameter.inputFile);
                if (inFileName.empty()) {
                    fprintf(stderr, "%s not exits or no permission to access.\n", parameter.inputFile.c_str());
                    return -1;
                }

                // Append a '/' if the input directory path doesn't end with one
                if (!(parameter.outputDir.back() == '/' || parameter.outputDir.back() == '\\')) {
                    std::filesystem::path outputDir = parameter.outputDir;
                    outputDir = outputDir / "";
                    parameter.outputDir = outputDir.string();
                }

                std::string outPath = PathUtil::getFilePath(parameter.outputDir);
                if (!PathUtil::fileExists(outPath)) {
                    // Try to create directory if it doesn't exist
                    outPath = PathUtil::createDir(parameter.outputDir);
                    if (outPath.empty()) {
                        fprintf(stderr, "%s not exits or no permission to access.\n", parameter.outputDir.c_str());
                        return -1;
                    }
                }
            }
        } else if (!parameter.outputFile.empty()) {     // File output specified
            // Convert output file to absolute path
            parameter.outputFile = PathUtil::getAbsPath(parameter.outputFile);
        } else {  // Neither output directory nor file specified
            if (parameter.inputFile == STDIN) {
                parameter.outputFile = STDOUT;
            } else {
                if (!PathUtil::fileExists(parameter.inputFile)) {
                    fprintf(stderr, "%s not exits or no permission to access.\n", parameter.inputFile.c_str());
                    return -1;
                }
            }
        }

        // Reference gene input, convert to absolute path
        if (!parameter.referenceGenic.empty()) {
            std::string abspath = PathUtil::getAbsPath(parameter.referenceGenic);
            if (abspath.empty()) {
                fprintf(stderr, "%s not exits or no permission to access.\n",
                        parameter.referenceGenic.c_str());
                return -1;
            }
            parameter.referenceGenic = abspath;
        }

        /* If -N is omitted, use the sibling <reference>.ni when it is a usable file.  -N wins. */
        if (!parameter.referenceGenic.empty() && parameter.niIndexFile.empty()) {
            parameter.niIndexFile = findSiblingNiIndex(parameter.referenceGenic);
        }

        return 0;
    }

    int32_t afterConstructProc() {
        ConfigManager::getInstance().init(parameter);
        return 0;
    }

    int32_t check() {
        return checkProc();
    }

    virtual int32_t checkProc() {
        if (parameter.outputFile != STDOUT) {
            // Output file exists, remind to use -f to force overwrite
            if (PathUtil::fileExists(parameter.outputFile) && !parameter.isOverwriteOutFile) {
                fprintf(stdout, "%s exits, use -f to force overwrite.\n", parameter.outputFile.c_str());
                return -1;
            }

            // File specified and overwrite, check write permission
            if (PathUtil::fileExists(parameter.outputFile)) {
                if (!PathUtil::fileWriteable(parameter.outputFile)) {
                    fprintf(stdout,"no permisstion to write %s.\n", parameter.outputFile.c_str());
                    return -1;
                }
            } else {  // File doesn't exist, need to check directory permission
                // Output file is absolute, so it includes a filename
                char separator = std::filesystem::path::preferred_separator;
                int pos = parameter.outputFile.find_last_of(separator);
                if (pos == -1) {
                    fprintf(stderr, "invalid file path, %s.\n", parameter.outputFile.c_str());
                    return -1;
                }

                std::string path = parameter.outputFile.substr(0, pos + 1);
                if (!PathUtil::fileExists(path)) {
                    fprintf(stderr, "%s not exists.\n", path.c_str());
                    return -1;
                }

                if (!PathUtil::fileWriteable(path)) {
                    fprintf(stderr, "no permssion to access %s.\n", parameter.outputFile.c_str());
                    return -1;
                }
            }
        }

        if (parameter.inputFile != STDIN) {
            if (!PathUtil::fileExists(parameter.inputFile)) {
                fprintf(stderr, "%s not exits.\n", parameter.inputFile.c_str());
                return -1;
            }

            if (!PathUtil::fileReadble(parameter.inputFile)) {
                fprintf(stderr, "no permission to access %s.\n", parameter.inputFile.c_str());
                return -1;
            }
        }

        if (parameter.compressLevel < 1 || parameter.compressLevel > 9) {
            fprintf(stderr, "Compress level %u is invalid, expected 1..9.\n",
                    (unsigned)parameter.compressLevel);
            return -1;
        }

        if (parameter.logLevel < 1 || parameter.logLevel > 6) {
            fprintf(stderr, "Log level %u is invalid, expected 1..6.\n",
                    (unsigned)parameter.logLevel);
            return -1;
        }

        if (!parameter.referenceGenic.empty()) {
            if (!PathUtil::fileExists(parameter.referenceGenic)) {
                fprintf(stderr, "Reference genic(%s) is not exists.\n", parameter.referenceGenic.c_str());
                return -1;
            }
            if (Reference::isNiFile(parameter.referenceGenic)) {
                fprintf(stderr, "%s is a pbgz index, pass it with --ni and give the FASTA to -r.\n",
                        parameter.referenceGenic.c_str());
                return -1;
            }
        }

        /* -r decides the reference; the index only accelerates and can fall back. */
        if (!parameter.niIndexFile.empty()) {
            if (parameter.referenceGenic.empty()) {
                fprintf(stderr, "--ni requires -r: the FASTA it was built from decides which reference is used.\n");
                return -1;
            }
            if (!PathUtil::fileExists(parameter.niIndexFile)) {
                fprintf(stderr, "Index file(%s) is not exists.\n", parameter.niIndexFile.c_str());
                return -1;
            }
        }

        return 0;
    }

    int32_t afterCheck() {
        return afterCheckProc();
    }

    virtual int32_t afterCheckProc() {
        // If file exists and force overwrite is configured, delete output file
        if (PathUtil::fileExists(parameter.outputFile) && parameter.isOverwriteOutFile) {
            PathUtil::removeFile(parameter.outputFile);
        }
        return 0;
    }

    virtual int32_t startEngine() {
        return 0;
    }
};

class CompressCmdProc : public CommandProc {
public:
    CompressCmdProc(PbgzParameter& para) : CommandProc(para) {}

    int32_t reconstructPorc() override {
        if (0 != CommandProc::reconstructPorc()) {
            return -1;
        }

        if (parameter.outputFile.empty() && parameter.outputDir.empty()) {
            std::string inputFile = PathUtil::getFileName(parameter.inputFile);
            if (inputFile.length() > 3 && PathUtil::suffixCheck(inputFile, ".gz")) {
                inputFile = inputFile.substr(0, inputFile.length() - 3);
            }
            parameter.outputFile = PathUtil::getFilePath(parameter.inputFile) + inputFile + ".pbgz";
        }

        if (!parameter.outputDir.empty() && parameter.outputFile.empty()) {
            std::string inputFile = PathUtil::getFileName(parameter.inputFile);
            if (inputFile.length() > 3 && PathUtil::suffixCheck(inputFile, ".gz")) {
                inputFile = inputFile.substr(0, inputFile.length() - 3);
            }
            parameter.outputFile = PathUtil::getFilePath(parameter.outputDir) + inputFile + ".pbgz";
        }
        return 0;
    }

    virtual int32_t checkProc() override {
        if (0 != CommandProc::checkProc()) {
            return -1;
        }

        if (parameter.isMakeIndex && parameter.inputFile != STDIN &&
            BlockUtil::isFastqBlock(BlockUtil::detectInputFileType(parameter.inputFile))) {
            fprintf(stderr, "The -i (index) parameter is only valid for SAM/BAM files.\n");
            return -1;
        }

        if (STDOUT != parameter.outputFile){
            if (PathUtil::isDir(parameter.outputFile)) {
                fprintf(stdout, "Output file cannot be directory.\n");
                return -1;
            }
            if (!PathUtil::suffixCheck(parameter.outputFile, "pbgz")) {
                fprintf(stdout, "Output file must be pbgz format.\n");
                return -1;
            }
        }
        return 0;
    }

    int32_t startEngine() override {
        // Implement compression engine startup logic
        engine = new CompressEngine(parameter);
        if (engine->init() != 0) {
            LOG_ERROR("Compress engine init error.");
            return -1;
        }

        int32_t ret = engine->start();
        return ret;
    }
};

class DecompressCmdProc : public CommandProc {
public:
    DecompressCmdProc(PbgzParameter& para) : CommandProc(para) {}

    int32_t reconstructPorc() override {
        if (0 != CommandProc::reconstructPorc()) {
            return -1;
        }
        if (parameter.outputFile.empty()) {
            // Decompression scenario, remove pbgz suffix from file
            std::string name = PathUtil::getFileName(parameter.inputFile);
            if (name.length() <= 5) {
                fprintf(stderr, "input file %s invalid.", name.c_str());
                return -1;
            }
            if (!PathUtil::suffixCheck(name, ".pbgz")) {
                fprintf(stdout, "Decompress file must be pbgz format.\n");
                return -1;
            }
            name.resize(name.length() - 5);

            /* Choose the output extension from the output format, on the bare name. */
            if (parameter.isDecToBam) {
                if (PathUtil::suffixCheck(name, ".sam") || PathUtil::suffixCheck(name, ".bam")) {
                    name.resize(name.length() - 4);
                }
                name += ".bam";
            } else if (parameter.isDecToGZ) {
                name += ".gz";
            } else if (PathUtil::suffixCheck(name, ".bam")) {
                name.resize(name.length() - 4);
                name += ".sam";
            }

            if (parameter.outputDir.empty()) {
                parameter.outputFile = PathUtil::getFilePath(parameter.inputFile) + name;
            } else {
                parameter.outputFile = PathUtil::getAbsPath(parameter.outputDir) + name;
            }
        }

        return 0;
    }

    int32_t checkProc() override {
        if (0 != CommandProc::checkProc()) {
            return -1;
        }
        if (parameter.isDecToGZ && parameter.isDecToBam) {
            fprintf(stdout, "-z and -b cannot be used together.\n");
            return -1;
        }
        if (STDIN != parameter.inputFile) {
            if (PathUtil::isDir(parameter.inputFile)) {
                fprintf(stdout, "Decompress file cannot be directory.\n");
                return -1;
            }

            if (!PathUtil::suffixCheck(parameter.inputFile, "pbgz")) {
                fprintf(stdout, "Decompress file must be pbgz format.\n");
                return -1;
            }
        }
        return 0;
    }


    int32_t startEngine() override {
        // Implement decompression engine startup logic
        engine = new DecompressEngine(parameter);
        if (engine->init() != 0) {
            return -1;
        }

        int32_t ret = engine->start();
        return ret;
    }
};

class IndexCmdProc : public CommandProc {
public:
    IndexCmdProc(PbgzParameter& para) : CommandProc(para) {}

    int32_t reconstructPorc() override {
        if (0 != CommandProc::reconstructPorc()) {
            return -1;
        }

        if (!parameter.outputFile.empty()) {
            return 0;
        }

        std::string inputFile = PathUtil::getFileName(parameter.inputFile);
        if (inputFile.length() <= 5) {
            fprintf(stderr, "input file %s invalid.", inputFile.c_str());
            return -1;
        }
        if (!PathUtil::suffixCheck(inputFile, ".pbgz")) {
            fprintf(stdout, "Decompress file must be pbgz format.\n");
            return -1;
        }

        inputFile = inputFile + ".pbgzi";
        if (parameter.isDecToGZ) {
            inputFile = inputFile + ".gz";
        }

        if (parameter.outputFile.empty() && parameter.outputDir.empty()) {
            parameter.outputFile = PathUtil::getFilePath(parameter.inputFile) + inputFile;
        } else if (!parameter.outputDir.empty() && parameter.outputFile.empty()) {
            parameter.outputFile = PathUtil::getFilePath(parameter.outputDir) + inputFile;
        }

        return 0;
    }

    int32_t checkProc() override {
        if (0 != CommandProc::checkProc()) {
            return -1;
        }

        if (STDIN != parameter.inputFile) {
            if (PathUtil::isDir(parameter.inputFile)) {
                fprintf(stdout, "Decompress file cannot be directory.\n");
                return -1;
            }

            if (!PathUtil::suffixCheck(parameter.inputFile, "pbgz")) {
                fprintf(stdout, "Decompress file must be pbgz format.\n");
                return -1;
            }
        }

        return 0;
    }

    int32_t startEngine() override {
        // Implement index engine startup logic
        engine = new IndexEngine(parameter);
        if (engine->init() != 0) {
            return -1;
        }
        return engine->start();
    }
};

class StatsCmdProc : public CommandProc {
public:
    StatsCmdProc(PbgzParameter& para) : CommandProc(para) {}

    int32_t reconstructPorc() override {
        if (parameter.inputFile.empty() || parameter.inputFile == "-" ||
            parameter.inputFile == STDIN) {
            fprintf(stderr, "pbgz stats requires a regular pbgz file.\n");
            return -1;
        }
        parameter.inputFile = PathUtil::getAbsPath(parameter.inputFile);
        if (parameter.outputFile.empty() || parameter.outputFile == "-") {
            parameter.outputFile = STDOUT;
        } else {
            parameter.outputFile = PathUtil::getAbsPath(parameter.outputFile);
        }
        return 0;
    }

    int32_t startEngine() override {
        if (parameter.outputFile != STDOUT) {
            if (freopen(parameter.outputFile.c_str(), "w", stdout) == nullptr) {
                fprintf(stderr, "pbgz stats: cannot open output '%s'\n",
                        parameter.outputFile.c_str());
                return 1;
            }
        }

        PbgzParameter statPara = parameter;
        statPara.outputFile = STDOUT;
        statPara.libraryMode = true;
        statPara.quiet = true;
        statPara.threadNum = 1;
        engine = MemoryUtil::safeNewClass<StatEngine>(statPara);
        if (engine == nullptr || engine->init() != 0) {
            return 1;
        }
        return engine->start() == 0 ? 0 : 1;
    }
};

class SortCmdProc : public CommandProc {
public:
    SortCmdProc(PbgzParameter& para) : CommandProc(para) {}

    int32_t reconstructPorc() override {
        if (0 != CommandProc::reconstructPorc()) {
            return -1;
        }

        const bool inputIsBam =
            parameter.inputFile != STDIN && BlockUtil::isBamFile(parameter.inputFile);
        const bool explicitOutputBam =
            !parameter.outputFile.empty() && PathUtil::suffixCheck(parameter.outputFile, ".bam");
        const bool explicitOutputSam =
            !parameter.outputFile.empty() &&
            (PathUtil::suffixCheck(parameter.outputFile, ".sam") ||
             PathUtil::suffixCheck(parameter.outputFile, ".sam.gz"));

        /* Default output format: BAM input -> BAM output; SAM input -> SAM output.
           -b forces BAM output, -z asks for gzip text output, and an explicit .bam/.sam
           output suffix selects that format unless -b/-z overrides it. */
        bool outputBam = false;
        if (parameter.isDecToBam) {
            outputBam = true;
        } else if (parameter.isDecToGZ) {
            outputBam = false;
        } else if (explicitOutputBam) {
            outputBam = true;
        } else if (explicitOutputSam) {
            outputBam = false;
        } else {
            outputBam = inputIsBam;
        }
        parameter.isDecToBam = outputBam;

        if (!parameter.outputFile.empty()) {
            return 0;
        }

        std::string inputFile = PathUtil::getFileName(parameter.inputFile);
        if (inputFile.length() > 3 && PathUtil::suffixCheck(inputFile, ".gz")) {
            inputFile = inputFile.substr(0, inputFile.length() - 3);
        }

        // Split the name around its last dot
        size_t lastDotPos = inputFile.find_last_of('.');
        std::string fileNamePrefix = inputFile;
        std::string fileExtension;
        if (lastDotPos != std::string::npos && lastDotPos > 0) {
            fileNamePrefix = inputFile.substr(0, lastDotPos);
            fileExtension = inputFile.substr(lastDotPos);
        }

        if (outputBam) {
            inputFile = fileNamePrefix + ".sort.bam";
        } else if (inputIsBam || fileExtension == ".bam") {
            inputFile = fileNamePrefix + ".sort.sam";
            if (parameter.isDecToGZ) {
                inputFile = inputFile + ".gz";
            }
        } else {
            if (!fileExtension.empty()) {
                inputFile = fileNamePrefix + ".sort" + fileExtension;
            } else {
                inputFile = inputFile + ".sort";
            }
            if (parameter.isDecToGZ) {
                inputFile = inputFile + ".gz";
            }
        }

        if (parameter.outputFile.empty() && parameter.outputDir.empty()) {
            parameter.outputFile = PathUtil::getFilePath(parameter.inputFile) + inputFile;
        } else if (!parameter.outputDir.empty() && parameter.outputFile.empty()) {
            parameter.outputFile = PathUtil::getFilePath(parameter.outputDir) + inputFile;
        }

        return 0;
    }

    int32_t checkProc() override {
        if (0 != CommandProc::checkProc()) {
            return -1;
        }

        if (parameter.isDecToBam && parameter.isDecToGZ) {
            fprintf(stderr, "-z and -b cannot be used together.\n");
            return -1;
        }

        return 0;
    }

    int32_t startEngine() override {
        // Implement index engine startup logic
        engine = new SortEngine(parameter);
        if (engine->init() != 0) {
            return -1;
        }
        return engine->start();
    }
} ;

/* Generate/load the reference index only at the path given by -r; no implicit caching. */
class MakeRefCmdProc : public CommandProc {
public:
    MakeRefCmdProc(PbgzParameter& para) : CommandProc(para) {}

    int32_t reconstructPorc() override {
        if (0 != CommandProc::reconstructPorc()) {
            return -1;
        }

        if (!parameter.outputFile.empty()) {
            return 0;
        }

        std::string inputFile = PathUtil::getFileName(parameter.inputFile);
        if (inputFile.empty()) {
            fprintf(stderr, "input file %s invalid.\n", parameter.inputFile.c_str());
            return -1;
        }
        inputFile += ".ni";

        if (parameter.outputDir.empty()) {
            parameter.outputFile = PathUtil::getFilePath(parameter.inputFile) + inputFile;
        } else {
            parameter.outputFile = PathUtil::getFilePath(parameter.outputDir) + inputFile;
        }
        return 0;
    }

    int32_t checkProc() override {
        if (STDIN == parameter.inputFile) {
            fprintf(stdout, "Reference file must be a regular file, not a pipe.\n");
            return -1;
        }

        if (0 != CommandProc::checkProc()) {
            return -1;
        }

        if (PathUtil::isDir(parameter.inputFile)) {
            fprintf(stdout, "Reference file cannot be directory.\n");
            return -1;
        }

        if (Reference::isNiFile(parameter.inputFile)) {
            fprintf(stdout, "%s is already a reference index.\n", parameter.inputFile.c_str());
            return -1;
        }
        return 0;
    }

    int32_t startEngine() override {
        Reference reference(parameter.inputFile, parameter.threadNum);
        if (!reference.makeNiFile(parameter.outputFile)) {
            fprintf(stderr, "Make reference index %s failed.\n", parameter.outputFile.c_str());
            return -1;
        }
        fprintf(stderr, "Reference index created: %s\n", parameter.outputFile.c_str());
        return 0;
    }
};

using CommandHandler = std::function<CommandProc*(PbgzParameter&)>;
// Subcommand structure
struct SubCommand {
    std::string name;               // Subcommand name, e.g., "compress"
    std::string description;        // Subcommand description
    std::vector<char> args;          // Options supported by subcommand
    CommandHandler handler;
};

static std::vector<SubCommand> subCommands = {
    {
        "compress",
        "Compress file to pbgz format",
        {'h', 'v', 'o', 'O', 'f', 'r', 'N', 'n', 't', 'l', 'm', 'e', 'i', 'g', 'G', 's'},
        [](PbgzParameter& para) {
            return MemoryUtil::safeNewClass<CompressCmdProc>(para);
        },
    },
    {
        "decompress",
        "Decompress file from pbgz file",
        {'h', 'v', 'o', 'O', 'f', 'r', 'N', 't', 'e', 'p', 'g', 'G', 'z', 'b'},
        [](PbgzParameter& para) {
            return MemoryUtil::safeNewClass<DecompressCmdProc>(para);
        },
    },
    {
        "index",
        "Create index file from pbgz file",
        {'h', 'v', 'o', 'O', 'f', 't', 'g', 'G'},
        [](PbgzParameter& para) {
            return MemoryUtil::safeNewClass<IndexCmdProc>(para);
        },
    },
    {
        "stats",
        "Show compression sizes, ratios and coders (cram-size style)",
        {'h', 'v', 'B', 'o', 'f', 'g', 'G'},
        [](PbgzParameter& para) {
            return MemoryUtil::safeNewClass<StatsCmdProc>(para);
        },
    },
    {
        "sort",
        "Sort SAM/BAM file",
        {'h', 'v', 'o', 'O', 'f', 't', 'g', 'G', 'z', 'b'},
        [](PbgzParameter& para) {
            return MemoryUtil::safeNewClass<SortCmdProc>(para);
        },
    },
    {
        "makeref",
        "Build a reusable index from a reference FASTA",
        {'h', 'o', 'O', 'f', 't', 'g', 'G'},
        [](PbgzParameter& para) {
            return MemoryUtil::safeNewClass<MakeRefCmdProc>(para);
        },
    },
};

void printUsage(const std::string& subCommandName = "") {
#define ALIGN " "
#define CMD_ARG(f, s, d, p) \
    fprintf(f, "%2s-%c,%s--%-12s%s\n", ALIGN, s, ALIGN, d, p)

    FILE *fp = stdout;
    fprintf(fp, "pbgz: %s\n", PbgzManager::getInstance().getVersion().c_str());

    if (subCommandName.empty()) {
        // Display general help information
        fprintf(fp, "Usage: pbgz subCommand [FILE] [OPTION]\n\n");
        fprintf(fp, "Available subcommands:\n");
        for (auto& cmd : subCommands) {
            fprintf(fp, "  %-12s %s\n", cmd.name.c_str(), cmd.description.c_str());
        }
        fprintf(fp, "\nUse 'pbgz help <subcommand>' for detailed information on a specific subcommand.\n");

        fprintf(fp, "\nExamples:\n");
        fprintf(fp, "  pbgz compress human.fq.gz -o /path/human.fq.gz.pbgz -r /path/ucsc.hg19.fa\n");
        fprintf(fp, "  pbgz decompress human.fq.gz.pbgz\n");
        fprintf(fp, "  pbgz index human.sam.gz.pbgz\n\n");
    } else {
        // Display specific subcommand help information
        SubCommand* targetCmd = nullptr;
        for (auto& cmd : subCommands) {
            if (cmd.name == subCommandName) {
                targetCmd = &cmd;
                break;
            }
        }

        if (!targetCmd) {
            fprintf(fp, "Error: Unknown subcommand '%s'\n\n", subCommandName.c_str());
            fprintf(fp, "Available subcommands:\n");
            for (auto& cmd : subCommands) {
                fprintf(fp, "  %-12s %s\n", cmd.name.c_str(), cmd.description.c_str());
            }
            fprintf(fp, "\nUse 'pbgz help' to see all available subcommands.\n\n");
            return;
        }

        fprintf(fp, "Usage: pbgz %s [FILE] [OPTION]\n\n", subCommandName.c_str());
        fprintf(fp, "Description: %s\n\n", targetCmd->description.c_str());
        fprintf(fp, "Options for %s:\n", subCommandName.c_str());

        // Display options supported by subcommand
        for (auto &a : pbgzArgs) {
            bool supported = false;
            for (char supportedArg : targetCmd->args) {
                if (a.argShort == supportedArg) {
                    supported = true;
                    break;
                }
            }
            if (supported) {
                CMD_ARG(fp, a.argShort, a.argLong.c_str(), a.argDescribe.c_str());
            }
        }

        // Display examples
        if (subCommandName == "compress") {
            fprintf(fp, "\nExample:\n");
            fprintf(fp, "  pbgz compress human.fq.gz -o /path/human.fq.gz.pbgz -r /path/ucsc.hg19.fa\n");
            fprintf(fp, "  pbgz compress input.fastq -O /output -t 8 -l 6\n\n");
        } else if (subCommandName == "decompress") {
            fprintf(fp, "\nExample:\n");
            fprintf(fp, "  pbgz decompress human.fq.gz.pbgz\n");
            fprintf(fp, "  pbgz decompress input.pbgz -O /output \n");
            fprintf(fp, "  pbgz decompress input.sam.pbgz -b\n\n");
        } else if (subCommandName == "index") {
            fprintf(fp, "\nExample:\n");
            fprintf(fp, "  pbgz index human.sam.gz.pbgz\n");
            fprintf(fp, "  pbgz index input.pbgz -O /output\n\n");
        } else if (subCommandName == "sort") {
            fprintf(fp, "\nExample:\n");
            fprintf(fp, "  pbgz sort human.sam -O /output\n");
            fprintf(fp, "  pbgz sort human.sam.gz -O /output -z\n");
            fprintf(fp, "  pbgz sort input.bam -O /output\n");
            fprintf(fp, "  pbgz sort input.sam -b -O /output\n\n");
        } else if (subCommandName == "makeref") {
            fprintf(fp, "\nExample:\n");
            fprintf(fp, "  pbgz makeref ucsc.hg19.fa -o /path/ucsc.hg19.ni\n");
            fprintf(fp, "  pbgz compress input.sam -o out.pbgz -r ucsc.hg19.fa --ni /path/ucsc.hg19.ni\n\n");
            fprintf(fp, "The index is never created implicitly, and it never replaces -r:\n");
            fprintf(fp, "-r names the reference; if --ni is omitted, <reference>.ni is used when it\n");
            fprintf(fp, "exists beside the FASTA, otherwise the FASTA is read directly. The index must\n");
            fprintf(fp, "carry that same file name and pass its own checksum, otherwise pbgz warns and\n");
            fprintf(fp, "builds the index from the FASTA, so the reference in use is always the one you chose.\n\n");
        }
    }
}

void printVersion() {
    fprintf(stdout, "pbgz: %s\n", PbgzManager::getInstance().getVersion().c_str());
}

int main(int argc, char** argv) {
    if (argc == 1) {
        printUsage();
        return 0;
    }

    // Check if the first argument is help or version
    std::string firstArg = argv[1];
    if (firstArg == "help") {
        if (argc >= 3) {
            // Display specific subcommand help information
            printUsage(argv[2]);
        } else {
            // Display general help information
            printUsage();
        }
        return 0;
    }

    if (firstArg == "version") {
        printVersion();
        return 0;
    }

    bool foundSubCommand = false;
    SubCommand* selectedSubCommand = nullptr;

    for (auto& subCmd : subCommands) {
        if (firstArg == subCmd.name) {
            foundSubCommand = true;
            selectedSubCommand = &subCmd;
            break;
        }
    }

    if (!foundSubCommand) {
        printUsage();
        return 0;
    }

    // Parse command line arguments
    PbgzParameter parameter;

    // Build option string containing only options supported by current subcommand
    std::string argOption = "";
    // Long-option table plus its all-zero terminator; a vector, not a VLA.
    std::vector<option> longopts(pbgzArgs.size() + 1);
    int optIndex = 0;

    for (uint32_t i = 0; i < pbgzArgs.size(); ++i) {
        // Keep only options supported by this subcommand
        bool supported = false;
        for (char supportedArg : selectedSubCommand->args) {
            if (pbgzArgs[i].argShort == supportedArg) {
                supported = true;
                break;
            }
        }

        if (supported) {
            longopts[optIndex] = {pbgzArgs[i].argLong.c_str(), pbgzArgs[i].hasFlag, nullptr, pbgzArgs[i].argShort};
            argOption += pbgzArgs[i].argShort;
            switch (pbgzArgs[i].hasFlag)
            {
            case optional_argument:
                argOption += "::";
                break;
            case required_argument:
                argOption += ":";
                break;
            case no_argument:
            default:
                break;
            }
            optIndex++;
        }
    }
    longopts[optIndex] = {nullptr, 0, nullptr, 0};

    // Reset optind to skip program name and subcommand
    optind = 2;

    int opt = 0;
    while((opt = getopt_long(argc, argv, argOption.c_str(), longopts.data(), NULL)) != -1) {
        switch (opt) {
        case 'z':{
            parameter.isDecToGZ = true;
            break;
        }
        case 'b': {
            parameter.isDecToBam = true;
            break;
        }
        case 'o': {
            parameter.outputFile = optarg;
            break;
        }
        case 'O':{
            parameter.outputDir = optarg;
            break;
        }
        case 'f':{
            parameter.isOverwriteOutFile = true;
            break;
        }
        case 'r':{
            parameter.referenceGenic = optarg;
            break;
        }
        case 'N':{
            parameter.niIndexFile = optarg;
            break;
        }
        case 'n': {
            parameter.isUnpackRef = true;
            break;
        }
        case 't': {
            int threads = 0;
            if (!parseBoundedInt("-t/--threads", optarg, 1, 1024, threads)) {
                return 1;
            }
            parameter.threadNum = static_cast<uint32_t>(threads);
            break;
        }
        case 'l': {
            int level = 0;
            if (!parseBoundedInt("-l/--level", optarg, 1, 9, level)) {
                return 1;
            }
            parameter.compressLevel = static_cast<uint8_t>(level);
            break;
        }
        case 'e': {
            parameter.isRemoveOriginFile = true;
            break;
        }
        case 'g': {
            int level = 0;
            if (!parseBoundedInt("-g/--loglevel", optarg, 1, 6, level)) {
                return 1;
            }
            parameter.logLevel = static_cast<uint8_t>(level);
            break;
        }
        case 'G': {
            parameter.logFile = optarg;
            break;
        }
        case 'p':{
            parameter.refeGenePos = optarg;
            break;
        }
        case 'i':
            parameter.isMakeIndex = true;
            break;
        case '?':
        case 'h':
            parameter.showHelp = true;
            break;
        case 's':
            parameter.showStat = true;
            break;
        case 'B':
            parameter.statBlocks = true;
            break;
        case 'v':
            parameter.verbose = true;
            break;
        case 'm': {
            /* Default archive; explicit "fast" changes it. */
            parameter.mode = PBGZ_MODE_ARCHIVE;
            if (optarg != nullptr && (strcmp(optarg, "fast") == 0 || strcmp(optarg, "f") == 0)) {
                parameter.mode = PBGZ_MODE_FAST;
            } else if (optarg != nullptr && (strcmp(optarg, "archive") != 0 && strcmp(optarg, "a") != 0)) {
                fprintf(stdout, "Unknown mode '%s' (expected archive|fast); using archive.\n", optarg);
            }
            break;
        }
        default:
            fprintf(stdout, "Use pbgz help %s to show usage.\n\n", selectedSubCommand->name.c_str());
            return 0;
        }
    }

    if (parameter.showHelp) {
        printUsage(selectedSubCommand->name);
        return 0;
    }

    // Process remaining arguments (input files)
    if (optind < argc) {
        if (argc - optind > 1) {
            fprintf(stdout, "Only one file is allowed");
            return 0;
        }
        parameter.inputFile = argv[optind];
    }

    // Create and execute command processor
    CommandProc* processor = selectedSubCommand->handler(parameter);
    if (!processor) {
        LOG_ERROR("Failed to create command processor");
        return -1;
    }

    if (processor->reconstruct() != 0) {
        LOG_ERROR("Command reconstruction failed");
        return -1;
    }

    if (processor->check() != 0) {
        LOG_ERROR("Command parameter check failed");
        return -1;
    }

    if (processor->afterCheck() != 0) {
        LOG_ERROR("Command parameter after check processs failed");
        return -1;
    }

    int32_t ret = processor->startEngine();
    if (ret != 0) {
        LOG_ERROR("Command start failed");
        /* Abnormal exit: clean up and delete any output file created. */
        PbgzManager::getInstance().exitProc(ret, nullptr);
    }

    MemoryUtil::safeDeleteClass(processor);
    return 0;
}
