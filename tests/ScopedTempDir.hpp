#pragma once

#include <filesystem>
#include <system_error>

namespace optirad::tests {

/// RAII scratch-directory guard for tests that write DICOM files under the temp
/// directory.
///
/// Removes `path` (recursively) when the guard goes out of scope, on every exit
/// path — including a mid-test ASSERT_* return, which skips any trailing manual
/// cleanup and leaks the fixture. The path is removed even if it was never
/// created. The same directory is also cleared on construction, so a fixture
/// never inherits the contents a previous aborted run left behind (the manual
/// `remove_all` the tests used to write before exporting did exactly this).
///
/// Declare the guard BEFORE the first ASSERT_* of the test, otherwise it is
/// never constructed on the failing path.
class ScopedTempDir {
public:
    explicit ScopedTempDir(std::filesystem::path path) : m_path(std::move(path)) {
        std::error_code ec;
        std::filesystem::remove_all(m_path, ec);
    }
    ~ScopedTempDir() {
        std::error_code ec;
        std::filesystem::remove_all(m_path, ec);
    }
    ScopedTempDir(const ScopedTempDir&) = delete;
    ScopedTempDir& operator=(const ScopedTempDir&) = delete;

    /// The guarded path, for building file names under it.
    const std::filesystem::path& path() const { return m_path; }

private:
    std::filesystem::path m_path;
};

} // namespace optirad::tests
