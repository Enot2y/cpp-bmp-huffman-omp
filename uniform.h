#pragma once

#include <map>

#include <boost/dynamic_bitset.hpp>

inline void increment(boost::dynamic_bitset<>& bits) {
	for (size_t i = 0; i < bits.size(); ++i) {
		bits[i].flip();
		if (bits[i] == 1) {
			break;
		}
	}
}

template<typename T, typename D>
std::map<T, boost::dynamic_bitset<>> uniform_coding(const std::map<T, D>& input_map) {
	size_t koding_size = 1;
	for (size_t i = 2; i < input_map.size(); i *= 2, ++koding_size);
	boost::dynamic_bitset<> mask(koding_size);
	std::map<T, boost::dynamic_bitset<>> uni_coding;
	for (auto s : input_map) {
		uni_coding[s.first] = mask;
		increment(mask);
	}
	return uni_coding;
}