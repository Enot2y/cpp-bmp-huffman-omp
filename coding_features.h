#pragma once

#include <map>
#include <iterator>
#include <type_traits>

#include <boost/dynamic_bitset.hpp>
#include <boost/multiprecision/cpp_int.hpp>

//average_value
template<typename T>
auto average_value(const std::map<T, boost::dynamic_bitset<>>& input_map) {
    if (input_map.empty()) {
        return boost::multiprecision::cpp_rational(0, 1);
    }

    boost::multiprecision::cpp_rational res(0, 1);
    for (const auto& t : input_map) {
        res += boost::multiprecision::cpp_rational(t.second.size(), input_map.size());
    }
    return res;
}

//coding
template<typename T, typename input_value>
auto coding_form_map(T b, const T& e,
    std::map<input_value, boost::dynamic_bitset<>>& coding_map) {

    boost::dynamic_bitset<> res;

    // Подсчёт общего размера
    size_t total_bits = 0;
    for (auto it = b; it != e; ++it) {
        total_bits += coding_map[*it].size();
    }
    res.resize(total_bits);

    // Прямая запись по индексам (без промежуточного вектора)
    size_t pos = 0;
    for (; b != e; ++b) {
        const auto& bits = coding_map[*b];
        size_t n = bits.size();
        for (size_t i = 0; i < n; ++i) {
            res[pos++] = bits[n - 1 - i];
        }
    }

    return res;
}

// Вариант 2: С transform
template<typename T, typename input_value, typename Transform>
auto coding_form_map(T b, const T& e,
    std::map<input_value, boost::dynamic_bitset<>>& coding_map,
    Transform&& transform) {

    boost::dynamic_bitset<> res;

    // Подсчёт общего размера
    size_t total_bits = 0;
    for (auto it = b; it != e; ++it) {
        total_bits += coding_map[transform(*it)].size();
    }
    res.resize(total_bits);

    // Прямая запись по индексам
    size_t pos = 0;
    for (; b != e; ++b) {
        const auto& bits = coding_map[transform(*b)];
        size_t n = bits.size();
        for (size_t i = 0; i < n; ++i) {
            res[pos++] = bits[n - 1 - i];
        }
    }

    return res;
}

//decoding
template<typename T, typename input_value, typename OutputIterator>
OutputIterator prefix_decoding(T b, const T e,
    std::map<input_value, boost::dynamic_bitset<>>& coding_map,
    OutputIterator out) {

    struct Node {
        input_value value;
        Node* children[2];
        bool is_leaf;

        Node() : children{ nullptr, nullptr }, is_leaf(false) {}

        // Рекурсивное удаление всех узлов
        void delete_all() {
            if (children[0]) {
                children[0]->delete_all();
                delete children[0];
                children[0] = nullptr;
            }
            if (children[1]) {
                children[1]->delete_all();
                delete children[1];
                children[1] = nullptr;
            }
        }
    };

    Node root;

    // Построение дерева
    for (const auto& [val, bits] : coding_map) {
        Node* node = &root;
        for (size_t i = 0; i < bits.size(); ++i) {
            int bit = bits[bits.size() - 1 - i];
            if (!node->children[bit]) {
                node->children[bit] = new Node();
            }
            node = node->children[bit];
        }
        node->is_leaf = true;
        node->value = val;
    }

    // Декодирование
    Node* node = &root;
    for (T it = b; it != e; ++it) {
        int bit = static_cast<int>(*it);

        // Проверка на корректность бита
        if (bit != 0 && bit != 1) {
            node = &root;
            continue;
        }

        // Проверка на существование ребра
        if (!node->children[bit]) {
            node = &root;
            continue;
        }

        node = node->children[bit];

        if (node->is_leaf) {
            *out = node->value;
            ++out;
            node = &root;
        }
    }

    // Правильная очистка всех узлов (рекурсивно)
    root.delete_all();

    return out;
}

//cmp_map
template<typename T>
auto count_map(T b, const T& e) {
    std::map<std::decay_t<decltype(*b)>, int> res;
    for (; b != e; ++b)
        ++res[*b];
    return res;
}

template<typename T, typename Transform>
auto count_map(T b, const T& e,Transform&& transform) {
    std::map<std::decay_t<decltype(transform(*b))>, int> res;
    for (; b != e; ++b)
        ++res[transform(*b)];
    return res;
}

template<typename T, typename Transform, typename Filter>
auto count_map(T b, const T& e, Transform&& transform, Filter&& filter) {
    std::map<std::decay_t<decltype(transform(*b))>, int> res;
    for (; b != e; ++b)
        if (filter(transform(*b)))
            ++res[transform(*b)];
    return res;
}
