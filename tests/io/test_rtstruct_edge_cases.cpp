#include <gtest/gtest.h>
#include "io/RTStructParser.hpp"
#include "geometry/StructureSet.hpp"
#include "geometry/Structure.hpp"

#include <dcmtk/dcmdata/dctk.h>
#include <dcmtk/dcmdata/dcuid.h>

#include <filesystem>
#include <string>
#include <vector>

// Edge-case coverage for the I7 fix (sequential deep-copy of DcmItems before the
// TBB parallel_for in RTStructParser::parse / ::parseContours). The clinical
// JOHN_DOE fixture only exercises well-formed data; these tests build synthetic
// RTSTRUCT files in a temp directory that hit the defensive paths the fix
// introduced: missing ContourSequence, empty ContourData, malformed coordinate
// counts, string-encoded ContourData, unknown/missing ROI numbers, and a
// high-contour-count ROI that exercises the inner parallel site at scale.
namespace optirad::tests {
namespace {

// ROI numbers are IS (integer string) VR in the standard; the parser reads them
// with findAndGetSint32, which converts from the string representation.
void addRoiName(DcmSequenceOfItems* seq, int number, const char* name) {
    DcmItem* item = new DcmItem();
    EXPECT_TRUE(item->putAndInsertString(DCM_ROINumber, std::to_string(number).c_str()).good());
    EXPECT_TRUE(item->putAndInsertString(DCM_ROIName, name).good());
    seq->append(item);
}

// ContourData has standard VR DS (decimal string), like the clinical fixtures
// (implicit-VR files); RTStructParser reads it through its string fallback.
void addContour(DcmSequenceOfItems* seq, const std::vector<Float64>& xyz) {
    DcmItem* item = new DcmItem();
    if (!xyz.empty()) {
        std::string joined;
        for (size_t i = 0; i < xyz.size(); ++i) {
            if (i) joined += '\\';
            joined += std::to_string(xyz[i]);
        }
        DcmDecimalString* ds = new DcmDecimalString(DCM_ContourData);
        EXPECT_TRUE(ds->putString(joined.c_str()).good());
        EXPECT_TRUE(item->insert(ds).good());
    }
    seq->append(item);
}

DcmItem* addRoi(DcmSequenceOfItems* roiContourSeq, int roiNumber,
                DcmSequenceOfItems* contourSeq /*nullptr = no ContourSequence*/) {
    DcmItem* item = new DcmItem();
    if (roiNumber > 0) {
        EXPECT_TRUE(item->putAndInsertString(DCM_ReferencedROINumber,
                                             std::to_string(roiNumber).c_str()).good());
    }
    if (contourSeq) {
        item->insert(contourSeq);
    }
    roiContourSeq->append(item);
    return item;
}

std::vector<Float64> square(double x0, double y0, double z) {
    return {x0, y0, z, x0 + 10, y0, z, x0 + 10, y0 + 10, z, x0, y0 + 10, z};
}

// Write a minimal RTSTRUCT-like file (only the tags RTStructParser reads).
std::string writeSyntheticRtStruct(const std::string& fileName) {
    DcmFileFormat ff;
    DcmDataset* ds = ff.getDataset();

    DcmSequenceOfItems* names = new DcmSequenceOfItems(DCM_StructureSetROISequence);
    addRoiName(names, 1, "BODY");
    addRoiName(names, 2, "NOSEQ");
    addRoiName(names, 3, "EMPTYDATA");
    addRoiName(names, 4, "ODDLEN");
    addRoiName(names, 5, "TEXTDATA");
    addRoiName(names, 6, "MANY");
    ds->insert(names);

    DcmSequenceOfItems* rois = new DcmSequenceOfItems(DCM_ROIContourSequence);

    // ROI 1: two valid contours.
    {
        DcmSequenceOfItems* cs = new DcmSequenceOfItems(DCM_ContourSequence);
        addContour(cs, square(0, 0, 0));
        addContour(cs, square(0, 0, 2));
        addRoi(rois, 1, cs);
    }
    // ROI 2: no ContourSequence at all.
    addRoi(rois, 2, nullptr);
    // ROI 3: one empty ContourData item + one valid one (empty must be filtered).
    {
        DcmSequenceOfItems* cs = new DcmSequenceOfItems(DCM_ContourSequence);
        addContour(cs, {});
        addContour(cs, square(0, 0, 4));
        addRoi(rois, 3, cs);
    }
    // ROI 4: ContourData with 4 values (not divisible by 3) -> dropped.
    {
        DcmSequenceOfItems* cs = new DcmSequenceOfItems(DCM_ContourSequence);
        DcmItem* bad = new DcmItem();
        DcmDecimalString* ds = new DcmDecimalString(DCM_ContourData);
        EXPECT_TRUE(ds->putString("1\\2\\3\\4").good());
        EXPECT_TRUE(bad->insert(ds).good());
        cs->append(bad);
        addRoi(rois, 4, cs);
    }
    // ROI 5: string-encoded (DS) ContourData -> parsed via fallback path.
    {
        DcmSequenceOfItems* cs = new DcmSequenceOfItems(DCM_ContourSequence);
        DcmItem* item = new DcmItem();
        item->putAndInsertString(DCM_ContourData, "1.5\\2.5\\7.25\\3.5\\2.5\\7.25\\3.5\\4.5\\7.25");
        cs->append(item);
        addRoi(rois, 5, cs);
    }
    // ROI 6: 40 contours -> exercises the inner parallel_for at scale.
    {
        DcmSequenceOfItems* cs = new DcmSequenceOfItems(DCM_ContourSequence);
        for (int k = 0; k < 40; ++k) {
            addContour(cs, square(k, k, k * 1.0));
        }
        addRoi(rois, 6, cs);
    }
    // ROI 7: ReferencedROINumber=7 has no entry in the name map -> "Unknown".
    {
        DcmSequenceOfItems* cs = new DcmSequenceOfItems(DCM_ContourSequence);
        addContour(cs, square(0, 0, 9));
        addRoi(rois, 7, cs);
    }
    // ROI item with NO ReferencedROINumber tag -> number 0 -> "Unknown".
    {
        DcmSequenceOfItems* cs = new DcmSequenceOfItems(DCM_ContourSequence);
        addContour(cs, square(0, 0, 11));
        addRoi(rois, 0, cs);
    }
    ds->insert(rois);

    const std::string path =
        (std::filesystem::temp_directory_path() / fileName).string();
    EXPECT_TRUE(ff.saveFile(path.c_str(), EXS_LittleEndianExplicit).good());
    return path;
}

const Structure* findStruct(const StructureSet& ss, const std::string& name) {
    for (size_t i = 0; i < ss.getCount(); ++i) {
        const Structure* s = ss.getStructure(i);
        if (s && s->getName() == name) return s;
    }
    return nullptr;
}

} // namespace

TEST(RTStructEdgeCaseTest, MalformedAndEmptyContourDataHandled) {
    const std::string path = writeSyntheticRtStruct("optirad_rtstruct_edge.dcm");
    RTStructParser parser;
    auto ss = parser.parse(path);
    ASSERT_NE(ss, nullptr);

    // 7 named ROIs + 1 unnamed item = 8 structure entries.
    EXPECT_EQ(ss->getCount(), 8u);

    const Structure* body = findStruct(*ss, "BODY");
    ASSERT_NE(body, nullptr);
    EXPECT_EQ(body->getContourCount(), 2u);
    EXPECT_EQ(body->getType(), "EXTERNAL");

    const Structure* noSeq = findStruct(*ss, "NOSEQ");
    ASSERT_NE(noSeq, nullptr);
    EXPECT_EQ(noSeq->getContourCount(), 0u);

    const Structure* empty = findStruct(*ss, "EMPTYDATA");
    ASSERT_NE(empty, nullptr);
    EXPECT_EQ(empty->getContourCount(), 1u) << "empty ContourData must be filtered out";

    const Structure* odd = findStruct(*ss, "ODDLEN");
    ASSERT_NE(odd, nullptr);
    EXPECT_EQ(odd->getContourCount(), 0u)
        << "ContourData length not divisible by 3 must be dropped";

    const Structure* text = findStruct(*ss, "TEXTDATA");
    ASSERT_NE(text, nullptr);
    ASSERT_EQ(text->getContourCount(), 1u);
    ASSERT_EQ(text->getContours()[0].points.size(), 3u);
    EXPECT_DOUBLE_EQ(text->getContours()[0].points[0][0], 1.5);
    EXPECT_DOUBLE_EQ(text->getContours()[0].points[2][1], 4.5);
    EXPECT_DOUBLE_EQ(text->getContours()[0].zPosition, 7.25);

    const Structure* many = findStruct(*ss, "MANY");
    ASSERT_NE(many, nullptr);
    EXPECT_EQ(many->getContourCount(), 40u);
    // Inner parallel site must map contour c to the c-th item, in order.
    for (size_t k = 0; k < many->getContourCount(); ++k) {
        ASSERT_EQ(many->getContours()[k].points.size(), 4u);
        EXPECT_DOUBLE_EQ(many->getContours()[k].zPosition, static_cast<double>(k));
        EXPECT_DOUBLE_EQ(many->getContours()[k].points[0][0], static_cast<double>(k));
    }

    // Unmapped ROI number and missing ReferencedROINumber both become "Unknown".
    size_t unknownCount = 0;
    for (size_t i = 0; i < ss->getCount(); ++i) {
        const Structure* s = ss->getStructure(i);
        if (s && s->getName() == "Unknown") ++unknownCount;
    }
    EXPECT_EQ(unknownCount, 2u);

    std::filesystem::remove(path);
}

TEST(RTStructEdgeCaseTest, SyntheticParseIsDeterministicAcrossRepeats) {
    const std::string path = writeSyntheticRtStruct("optirad_rtstruct_det.dcm");
    RTStructParser parser;

    auto first = parser.parse(path);
    ASSERT_NE(first, nullptr);
    for (int run = 0; run < 3; ++run) {
        auto again = parser.parse(path);
        ASSERT_NE(again, nullptr) << "run " << run;
        ASSERT_EQ(again->getCount(), first->getCount());
        for (size_t i = 0; i < first->getCount(); ++i) {
            const Structure* a = first->getStructure(i);
            const Structure* b = again->getStructure(i);
            ASSERT_NE(a, nullptr);
            ASSERT_NE(b, nullptr);
            EXPECT_EQ(a->getName(), b->getName());
            ASSERT_EQ(a->getContourCount(), b->getContourCount()) << a->getName();
            for (size_t c = 0; c < a->getContourCount(); ++c) {
                EXPECT_EQ(a->getContours()[c].points, b->getContours()[c].points)
                    << a->getName() << " contour " << c << " run " << run;
            }
        }
    }
    std::filesystem::remove(path);
}

TEST(RTStructEdgeCaseTest, MissingOrNonRtStructFileReturnsGracefully) {
    RTStructParser parser;
    EXPECT_EQ(parser.parse("/nonexistent/path/rtstruct.dcm"), nullptr);

    // A valid DICOM file that is not an RTSTRUCT (no ROI sequences at all).
    DcmFileFormat ff;
    DcmDataset* ds = ff.getDataset();
    ds->putAndInsertString(DCM_SOPClassUID, UID_CTImageStorage);
    ds->putAndInsertString(DCM_PatientName, "NO_ROIS");
    const std::string path =
        (std::filesystem::temp_directory_path() / "optirad_rtstruct_empty.dcm").string();
    ASSERT_TRUE(ff.saveFile(path.c_str(), EXS_LittleEndianExplicit).good());

    auto ss = parser.parse(path);
    ASSERT_NE(ss, nullptr) << "no-ROI file should yield an empty set, not failure";
    EXPECT_EQ(ss->getCount(), 0u);
    std::filesystem::remove(path);
}

} // namespace optirad::tests
