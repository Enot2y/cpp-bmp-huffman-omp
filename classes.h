#pragma once

#ifndef _CRT_SECURE_NO_WARNINGS
#define _CRT_SECURE_NO_WARNINGS
#endif

#include <iostream>
#include <map>
#include <vector>
#include <algorithm>
#include <string>
#include <cmath>
#include <filesystem>
#include <iomanip>

#include <future>
#include <execution>

#include <boost/dynamic_bitset.hpp>
#include <boost/multiprecision/cpp_int.hpp>

#include <boost/gil.hpp>
#include <boost/gil/extension/io/bmp.hpp>

#include "haffman.h"
#include "uniform.h"
#include "coding_features.h"

std::map<char, boost::dynamic_bitset<>> fano_coding(const std::map<char, boost::multiprecision::cpp_rational>& map_prob);
boost::multiprecision::cpp_rational average_value(std::map<char, boost::dynamic_bitset<>>& input_map);
double entropy(const std::map<char, boost::multiprecision::cpp_rational>& probabilities);
void test_cod_dec(const std::string& bmp_img);
std::string add_suffix(const std::string& filename, const std::string& suffix);

template<typename T, typename D, typename Compare>
std::vector<std::pair<T, D>> sort_map(const std::map<T, D>& map_sort, Compare comp) {
    std::vector<std::pair<T, D>> res(map_sort.begin(), map_sort.end());
    std::sort(res.begin(), res.end(),
        [&comp](const auto& a, const auto& b) {
            return comp(a.second, b.second);
        });
    return res;
}

template<typename T, typename D>
void show_map(const std::map<T, D>& input_map, std::ostream& os) {
	for (auto s : input_map)
		os << s.first << " - : " << s.second << "\n";
}

template<typename Key, typename Value>
std::map<Key, Value> mergeMapsWithSum() {
    return std::map<Key, Value>();
}

template<typename Key, typename Value, typename... Maps>
std::map<Key, Value> mergeMapsWithSum(const std::map<Key, Value>& first, const Maps&... rest) {
    std::map<Key, Value> result = first;

    // Рекурсивно объединяем остальные
    if constexpr (sizeof...(rest) > 0) {
        auto rest_result = mergeMapsWithSum<Key, Value>(rest...);
        for (const auto& [key, value] : rest_result) {
            result[key] += value;
        }
    }

    return result;
}

template <typename Image>
size_t get_image_memory_size(const Image& img) {
    return img.width() * img.height() * sizeof(typename Image::value_type);
}