// Host-only ORANGE input adapter for the Studio native CT writer.
// No storage changes. No Celeritas private fields, interposition, or device code.
// All geometry metadata is still decoded by the installed ORANGE implementation.
#pragma once

#include <cstdint>
#include <fstream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <unordered_set>
#include <utility>
#include <variant>
#include <vector>

#include <nlohmann/json.hpp>

#include "orange/OrangeInput.hh"
#include "orange/OrangeInputIO.json.hh"

namespace studio_ct_input
{
namespace detail
{
using Json = nlohmann::json;

// The compressed document uses a marker at the exact location of the replaced
// data. Forbid escaped keys or repeated keys so the marker cannot bind to a
// different object, nor be hidden by a second "translations" array.
inline Json metadata(std::string_view head, std::string_view tail)
{
    constexpr std::string_view marker = "__StudioCT_input_v1__";
    if (head.find('\\') != head.npos || tail.find('\\') != tail.npos
        || head.find(marker) != head.npos || tail.find(marker) != tail.npos)
        return {};
    std::string small(head);
    small.append("\"__StudioCT_input_v1__\"],\"translations\":[0,0,0");
    small.append(tail);
    bool duplicate = false;
    std::vector<std::unordered_set<std::string>> keys;
    auto check = [&](int, Json::parse_event_t event, Json& token) {
        if (event == Json::parse_event_t::object_start) keys.emplace_back();
        if (event == Json::parse_event_t::key)
            duplicate |= !keys.back().insert(token.get<std::string>()).second;
        if (event == Json::parse_event_t::object_end) keys.pop_back();
        return true;
    };
    auto doc = Json::parse(small, check, false);
    if (duplicate || doc.is_discarded() || !doc.is_object() || doc.size() != 4
        || doc.at("_format") != "ORANGE" || doc.at("_units") != "cgs"
        || doc.at("_version") != 0)
        return {};
    auto& units = doc.at("universes");
    if (!units.is_array() || units.size() < 7 || units.size() > 258)
        return {};
    auto const& world = units.at(0);
    auto const& flags = world.at("volumes").at(0).at("flags");
    if (world.at("_type") != "unit" || world.at("md").at("name") != "world"
        || !flags.is_number_unsigned())
        return {};
    bool supported = units.size() == 7 && flags == 0x5b11;
#if defined(STUDIO_CT_DENSITY_NAV) || defined(STUDIO_CT_EXTENDED_MEDIA)
    supported |= flags == 0x5f11;
#endif
    if (!supported) return {};
    auto& rect = units.at(1);
    if (rect.size() != 7 || rect.at("_type") != "rectarray"
        || rect.at("md").at("name") != "phantom"
        || rect.at("daughters") != Json::array({std::string(marker)})
        || rect.at("translations") != Json::array({0, 0, 0}))
        return {};
    rect.at("daughters") = Json::array({2});
    return doc;
}

// Recognize exactly 3N comma-separated zeroes, so every transform is the same
// NoTransformation as the installed loader constructs for a zero translation.
inline bool all_zero(std::string_view text)
{
    if (text.empty() || text.size() % 6 != 5) return false;
    constexpr std::string_view block = "0,0,0,0,0,0,0,0,0,0,0,0,";
    while (text.size() >= block.size())
    {
        if (text.substr(0, block.size()) != block) return false;
        text.remove_prefix(block.size());
    }
    return text == block.substr(0, text.size());
}

// Consume every separator and decimal digit. A daughter ID is the zero-based
// material ID plus two. Never modify the input byte order or infer missing IDs.
inline bool decode_ids(std::string_view text, std::size_t count, unsigned media,
                       std::vector<std::uint8_t>& ids)
{
    if (count == 0 || media < 5 || media > 256
        || text.size() + 1 < 2 * count || text.size() + 1 > 4 * count)
        return false;
    ids.resize(count);
    std::size_t pos = 0;
    for (auto& code : ids)
    {
        if (pos >= text.size() || text[pos] < '1' || text[pos] > '9') return false;
        unsigned id = text[pos++] - '0';
        while (pos < text.size() && text[pos] != ',')
        {
            if (text[pos] < '0' || text[pos] > '9' || id > 25) return false;
            id = 10 * id + (text[pos++] - '0');
        }
        if (id < 2 || id >= media + 2) return false;
        code = static_cast<std::uint8_t>(id - 2);
        ++pos;
    }
    return pos == text.size() + 1;
}

inline bool decode(std::string_view raw, celeritas::OrangeInput& result)
{
    using namespace celeritas;
    constexpr std::string_view prefix = ",\"daughters\":[";
    constexpr std::string_view mid = "],\"translations\":[";
    auto m = raw.find(mid);
    if (m == raw.npos) return false;
    auto p = raw.rfind(prefix, m);
    if (p == raw.npos) return false;
    auto first = p + prefix.size();
    auto t = m + mid.size();
    auto last = raw.find("]},", t);
    if (first >= m || last == raw.npos || first + raw.size() - last > (16u << 20)
        || raw.find(mid, last) != raw.npos)
        return false;
    auto zeros = raw.substr(t, last - t);
    if (!all_zero(zeros)) return false;
    auto n = (zeros.size() + 1) / 6;
    if (n < 27 || n > 2000000000u) return false;
    Json doc = metadata(raw.substr(0, first), raw.substr(last));
    if (doc.is_null()) return false;
    auto const& units = doc.at("universes");
    auto const& rect = units.at(1);
    std::uint64_t cells = 1;
    for (auto key : {"x", "y", "z"})
    {
        auto const& axis = rect.at(key);
        if (!axis.is_array() || axis.size() < 4 || axis.size() > 1000001) return false;
        cells *= axis.size() - 1;
    }
    if (cells != n) return false;
    std::vector<std::uint8_t> codes;
    if (!decode_ids(raw.substr(first, m - first), n, units.size() - 2, codes))
        return false;
    OrangeInput input;
    doc.get_to(input);
    auto& array = std::get<RectArrayInput>(input.universes.at(1));
    if (array.daughters.size() != 1
        || !std::holds_alternative<NoTransformation>(array.daughters[0].transform))
        return false;
    auto identity = array.daughters.front();
    array.daughters.clear();
    array.daughters.reserve(n);
    for (unsigned code : codes)
    {
        identity.univ_id = UnivId{2u + code};
        array.daughters.push_back(identity);
    }
    result = std::move(input);
    return true;
}
} // namespace detail

// Return the recognized cell count for diagnostics, 0 for the original parser.
// Limit the temporary input buffer and release it before building OrangeParams.
// File I/O errors and original parser/constructor failures must propagate.
inline std::size_t read(std::ifstream& file, celeritas::OrangeInput& output)
{
    file.seekg(0, std::ios::end);
    std::streamoff length = file.tellg();
    file.seekg(0);
    if (!file || length < 0)
        throw std::runtime_error("Cannot determine ORANGE geometry size");
    if (length > (512ll << 20))
    {
        nlohmann::json::parse(file).get_to(output);
        return 0;
    }
    std::string raw(static_cast<std::size_t>(length), '\0');
    if (!file.read(raw.data(), length) || file.peek() != EOF || file.bad())
        throw std::runtime_error("Incomplete or changing ORANGE geometry input");
    try
    {
        if (detail::decode(raw, output))
            return std::get<celeritas::RectArrayInput>(output.universes.at(1)).daughters.size();
    }
    catch (nlohmann::json::exception const&)
    {
        // Unknown schema: let the original parser report any input error.
    }
    nlohmann::json::parse(raw).get_to(output);
    return 0;
}
} // namespace studio_ct_input
