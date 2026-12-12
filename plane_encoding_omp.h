#pragma once

// Экспериментальный модуль многопоточного кодирования/декодирования (OpenMP).
// Для включения раскомментируйте строку ниже или передайте флаг
// -DEXPERIMENTAL_OMP при сборке: #define EXPERIMENTAL_OMP

#ifdef EXPERIMENTAL_OMP

#include <map>
#include <omp.h>
#include <vector>

#include <fstream>
#include <iostream>

#include <boost/dynamic_bitset.hpp>
#include <boost/gil.hpp>
#include <boost/gil/extension/io/bmp.hpp>

#include "coding_features.h"
#include "haffman.h"

// ==================== СТРУКТУРА ДЛЯ ЗАШИФРОВАННОГО ИЗОБРАЖЕНИЯ
// ====================

struct EncryptedPlaneImage {
  boost::dynamic_bitset<> encrypted_data;
  size_t width;
  size_t height;
  std::map<uint8_t, boost::dynamic_bitset<>> coding_table_R;
  std::map<uint8_t, boost::dynamic_bitset<>> coding_table_G;
  std::map<uint8_t, boost::dynamic_bitset<>> coding_table_B;
};

// ==================== ПАРАЛЛЕЛЬНОЕ ИЗВЛЕЧЕНИЕ КАНАЛОВ ====================

template <typename View>
void extractChannelsParallel(const View &view, std::vector<uint8_t> &red,
                             std::vector<uint8_t> &green,
                             std::vector<uint8_t> &blue) {
  size_t total_pixels = view.width() * view.height();
  red.resize(total_pixels);
  green.resize(total_pixels);
  blue.resize(total_pixels);

#pragma omp parallel for
  for (size_t idx = 0; idx < total_pixels; ++idx) {
    auto it = view.begin() + idx;
    red[idx] = (*it)[0];
    green[idx] = (*it)[1];
    blue[idx] = (*it)[2];
  }
}

// ==================== ПАРАЛЛЕЛЬНЫЙ ПОДСЧЁТ ЧАСТОТ ====================

template <typename T>
std::map<T, int> count_map_parallel(const std::vector<T> &data) {
  std::map<T, int> global_map;

#pragma omp declare reduction(                                                 \
        merge : std::map<T, int> : for (auto &pair : omp_out)                  \
            omp_in[pair.first] += pair.second)                                 \
    initializer(omp_priv = omp_orig)

#pragma omp parallel for reduction(merge : global_map)
  for (size_t i = 0; i < data.size(); ++i) {
#pragma omp atomic
    global_map[data[i]]++;
  }

  return global_map;
}

// ==================== ПАРАЛЛЕЛЬНОЕ КОДИРОВАНИЕ КАНАЛА ====================

template <typename T, typename input_value>
boost::dynamic_bitset<> coding_form_map_parallel(
    const std::vector<T> &data,
    std::map<input_value, boost::dynamic_bitset<>> &coding_map) {

  size_t total_bits = 0;
  for (const auto &val : data) {
    total_bits += coding_map[val].size();
  }

  boost::dynamic_bitset<> res(total_bits);

  std::vector<size_t> starts(data.size());
  size_t pos = 0;
  for (size_t i = 0; i < data.size(); ++i) {
    starts[i] = pos;
    pos += coding_map[data[i]].size();
  }

#pragma omp parallel for
  for (size_t i = 0; i < data.size(); ++i) {
    const auto &bits = coding_map[data[i]];
    size_t n = bits.size();
    size_t start = starts[i];
    for (size_t j = 0; j < n; ++j) {
      res[start + j] = bits[n - 1 - j];
    }
  }

  return res;
}

// ==================== ПАРАЛЛЕЛЬНОЕ КОДИРОВАНИЕ ИЗОБРАЖЕНИЯ
// ====================

template <typename View>
EncryptedPlaneImage encodePlaneToEncryptedParallel(const View &view) {
  using namespace boost::gil;

  EncryptedPlaneImage result;
  result.width = view.width();
  result.height = view.height();

  size_t total_pixels = view.width() * view.height();

  std::vector<uint8_t> red_channel, green_channel, blue_channel;
  extractChannelsParallel(view, red_channel, green_channel, blue_channel);

  std::map<uint8_t, int> freq_R, freq_G, freq_B;

#pragma omp parallel sections
  {
#pragma omp section
    {
      freq_R = count_map_parallel(red_channel);
    }
#pragma omp section
    {
      freq_G = count_map_parallel(green_channel);
    }
#pragma omp section
    {
      freq_B = count_map_parallel(blue_channel);
    }
  }

#pragma omp parallel sections
  {
#pragma omp section
    {
      result.coding_table_R = haffman_coding(freq_R);
    }
#pragma omp section
    {
      result.coding_table_G = haffman_coding(freq_G);
    }
#pragma omp section
    {
      result.coding_table_B = haffman_coding(freq_B);
    }
  }

  boost::dynamic_bitset<> coded_R, coded_G, coded_B;

#pragma omp parallel sections
  {
#pragma omp section
    {
      coded_R = coding_form_map_parallel(red_channel, result.coding_table_R);
    }
#pragma omp section
    {
      coded_G = coding_form_map_parallel(green_channel, result.coding_table_G);
    }
#pragma omp section
    {
      coded_B = coding_form_map_parallel(blue_channel, result.coding_table_B);
    }
  }

  result.encrypted_data.resize(coded_R.size() + coded_G.size() +
                               coded_B.size());
  size_t pos = 0;
  for (size_t i = 0; i < coded_R.size(); ++i)
    result.encrypted_data[pos++] = coded_R[i];
  for (size_t i = 0; i < coded_G.size(); ++i)
    result.encrypted_data[pos++] = coded_G[i];
  for (size_t i = 0; i < coded_B.size(); ++i)
    result.encrypted_data[pos++] = coded_B[i];

  return result;
}

// ==================== ПАРАЛЛЕЛЬНОЕ ДЕКОДИРОВАНИЕ КАНАЛА ====================

template <typename input_value>
std::vector<uint8_t> decode_channel_parallel(
    const boost::dynamic_bitset<> &coded,
    const std::map<input_value, boost::dynamic_bitset<>> &coding_map,
    size_t output_size) {

  std::vector<uint8_t> result(output_size);

  struct Node {
    input_value value;
    Node *children[2];
    bool is_leaf;

    Node() : children{nullptr, nullptr}, is_leaf(false) {}
    ~Node() {
      delete children[0];
      delete children[1];
    }
  };

  Node root;
  for (const auto &[val, bits] : coding_map) {
    Node *node = &root;
    for (size_t i = 0; i < bits.size(); ++i) {
      int bit = bits[bits.size() - 1 - i];
      if (!node->children[bit])
        node->children[bit] = new Node();
      node = node->children[bit];
    }
    node->is_leaf = true;
    node->value = val;
  }

  size_t num_threads = omp_get_max_threads();
  std::vector<size_t> block_starts(num_threads + 1, 0);
  size_t bits_per_thread = coded.size() / num_threads;

  for (size_t t = 0; t < num_threads; ++t) {
    block_starts[t] = t * bits_per_thread;
  }
  block_starts[num_threads] = coded.size();

  std::vector<size_t> out_indices(num_threads, 0);

#pragma omp parallel for
  for (size_t t = 0; t < num_threads; ++t) {
    size_t start_bit = block_starts[t];
    size_t end_bit = block_starts[t + 1];

    Node *node = &root;
    size_t local_idx = 0;

    for (size_t i = start_bit; i < end_bit && local_idx < output_size; ++i) {
      int bit = coded[i] ? 1 : 0;

      if (!node->children[bit]) {
        node = &root;
        continue;
      }

      node = node->children[bit];

      if (node->is_leaf) {
        result[local_idx++] = node->value;
        node = &root;
      }
    }

    out_indices[t] = local_idx;
  }

  return result;
}

// ==================== ПАРАЛЛЕЛЬНОЕ ДЕКОДИРОВАНИЕ ИЗОБРАЖЕНИЯ
// ====================

template <typename View>
void decodeEncryptedToPlaneParallel(const EncryptedPlaneImage &encrypted,
                                    View &view) {
  using namespace boost::gil;

  size_t total_pixels = encrypted.width * encrypted.height;

  size_t chunk_size = encrypted.encrypted_data.size() / 3;

  boost::dynamic_bitset<> coded_R(chunk_size);
  boost::dynamic_bitset<> coded_G(chunk_size);
  boost::dynamic_bitset<> coded_B(chunk_size);

  const auto &data = encrypted.encrypted_data;
#pragma omp parallel for
  for (size_t i = 0; i < chunk_size; ++i) {
    coded_R[i] = data[i];
    coded_G[i] = data[chunk_size + i];
    coded_B[i] = data[2 * chunk_size + i];
  }

  std::vector<uint8_t> red_channel, green_channel, blue_channel;

#pragma omp parallel sections
  {
#pragma omp section
    {
      red_channel = decode_channel_parallel(coded_R, encrypted.coding_table_R,
                                            total_pixels);
    }
#pragma omp section
    {
      green_channel = decode_channel_parallel(coded_G, encrypted.coding_table_G,
                                              total_pixels);
    }
#pragma omp section
    {
      blue_channel = decode_channel_parallel(coded_B, encrypted.coding_table_B,
                                             total_pixels);
    }
  }

#pragma omp parallel for
  for (size_t idx = 0; idx < total_pixels; ++idx) {
    auto it = view.begin() + idx;
    (*it)[0] = red_channel[idx];
    (*it)[1] = green_channel[idx];
    (*it)[2] = blue_channel[idx];
  }
}

// ==================== ФУНКЦИИ ДЛЯ РАБОТЫ С ФАЙЛАМИ ====================

inline void saveEncryptedPlaneImage(const EncryptedPlaneImage &encrypted,
                                    const std::string &filename) {
  std::ofstream file(filename, std::ios::binary);
  if (!file.is_open()) {
    throw std::runtime_error("Cannot open file: " + filename);
  }

  file.write(reinterpret_cast<const char *>(&encrypted.width),
             sizeof(encrypted.width));
  file.write(reinterpret_cast<const char *>(&encrypted.height),
             sizeof(encrypted.height));

  size_t data_size = encrypted.encrypted_data.size();
  file.write(reinterpret_cast<const char *>(&data_size), sizeof(data_size));

  std::vector<uint8_t> data_bytes((data_size + 7) / 8, 0);
  for (size_t i = 0; i < data_size; ++i) {
    if (encrypted.encrypted_data[i]) {
      data_bytes[i / 8] |= (1 << (i % 8));
    }
  }
  file.write(reinterpret_cast<const char *>(data_bytes.data()),
             data_bytes.size());

  file.close();
}

inline EncryptedPlaneImage
loadEncryptedPlaneImage(const std::string &filename) {
  std::ifstream file(filename, std::ios::binary);
  if (!file.is_open()) {
    throw std::runtime_error("Cannot open file: " + filename);
  }

  EncryptedPlaneImage result;

  file.read(reinterpret_cast<char *>(&result.width), sizeof(result.width));
  file.read(reinterpret_cast<char *>(&result.height), sizeof(result.height));

  size_t data_size;
  file.read(reinterpret_cast<char *>(&data_size), sizeof(data_size));

  size_t bytes_size = (data_size + 7) / 8;
  std::vector<uint8_t> data_bytes(bytes_size);
  file.read(reinterpret_cast<char *>(data_bytes.data()), bytes_size);

  result.encrypted_data.resize(data_size);
  for (size_t i = 0; i < data_size; ++i) {
    result.encrypted_data[i] = (data_bytes[i / 8] >> (i % 8)) & 1;
  }

  file.close();
  return result;
}

inline EncryptedPlaneImage loadAndEncode(const std::string &bmp_filename) {
  using namespace boost::gil;

  rgb8_image_t img;
  read_image(bmp_filename, img, bmp_tag());
  auto view = const_view(img);

  std::cout << "Загружено изображение: " << img.width() << "x" << img.height()
            << std::endl;

  auto encoded = encodePlaneToEncryptedParallel(view);

  std::cout << "Закодировано (сжато) до: " << encoded.encrypted_data.size()
            << " бит (" << encoded.encrypted_data.size() / 8 << " байт)"
            << std::endl;

  return encoded;
}

#endif // EXPERIMENTAL_OMP
