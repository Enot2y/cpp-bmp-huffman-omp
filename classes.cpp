#include "classes.h"

double entropy(
    const std::map<char, boost::multiprecision::cpp_rational> &probabilities) {
  double entropy = 0.0;
  for (auto s : probabilities) {
    double p = s.second.convert_to<double>();
    if (p > 0)
      entropy -= p * std::log2(p);
  }
  return entropy;
}

boost::multiprecision::cpp_rational
average_value(std::map<char, boost::dynamic_bitset<>> &input_map) {
  boost::multiprecision::cpp_rational res(0, 1);
  for (auto s : input_map)
    res += boost::multiprecision::cpp_rational(input_map[s.first].size(),
                                               input_map.size());
  return res;
}

boost::dynamic_bitset<> brainsplit(
    const std::vector<std::pair<char, boost::multiprecision::cpp_rational>>
        &values) {
  typedef boost::multiprecision::cpp_rational Rational;
  typedef boost::dynamic_bitset<> Bitset;

  int n = static_cast<int>(values.size());
  if (n == 0 || n == 1) {
    return Bitset(n);
  }
  if (n > 64) {
    std::cout << "Предупреждение: количество элементов > 64, "
              << "dynamic_bitset будет использован, но производительность "
                 "может снизиться"
              << std::endl;
  }
  Rational total = 0;
  for (const auto &t : values)
    total += t.second;
  Rational target = total / 2;

  // DP: сумма -> битовая маска
  std::map<Rational, Bitset> dp;
  dp[Rational(0)] = Bitset(n);
  for (int i = 0; i < n; ++i) {
    std::map<Rational, Bitset> newStates = dp;
    for (auto it = dp.begin(); it != dp.end(); ++it) {
      Rational newSum = it->first + values[i].second;
      if (newSum <= target) {
        Bitset newMask = it->second;
        newMask.set(i);
        auto insertResult = newStates.insert(std::make_pair(newSum, newMask));
        if (!insertResult.second) {
          if (insertResult.first->second.count() > newMask.count()) {
            insertResult.first->second = newMask;
          }
        }
      }
    }
    dp.swap(newStates);
  }

  Rational bestSum = 0;
  Bitset bestMask(n);
  for (std::map<Rational, Bitset>::const_iterator it = dp.begin();
       it != dp.end(); ++it) {
    if (it->first > bestSum) {
      bestSum = it->first;
      bestMask = it->second;
    }
  }
  return bestMask;
}

void fano_coding_rec(
    const std::vector<std::pair<char, boost::multiprecision::cpp_rational>>
        &values,
    std::map<char, boost::dynamic_bitset<>> &res,
    boost::dynamic_bitset<> now_iter) {
  if (values.empty()) {
    return;
  }
  if (values.size() == 1) {
    res[values[0].first] = now_iter;
    return;
  }
  boost::dynamic_bitset<> mask = brainsplit(values);
  std::vector<std::pair<char, boost::multiprecision::cpp_rational>> val1, val2;
  for (size_t i = 0; i < values.size(); ++i)
    if (mask.test(i))
      val1.push_back(values[i]);
    else
      val2.push_back(values[i]);
  if (val1.empty() || val2.empty()) {
    std::cerr << "Ошибка: пустая группа при разделении!" << std::endl;
    return;
  }
  now_iter.push_front(0);
  fano_coding_rec(val1, res, now_iter);
  now_iter.set(0, 1);
  fano_coding_rec(val2, res, now_iter);
}

std::map<char, boost::dynamic_bitset<>> fano_coding(
    const std::map<char, boost::multiprecision::cpp_rational> &map_prob) {
  std::vector<std::pair<char, boost::multiprecision::cpp_rational>> vec =
      sort_map(map_prob,
               [](boost::multiprecision::cpp_rational a,
                  boost::multiprecision::cpp_rational b) { return a > b; });
  std::map<char, boost::dynamic_bitset<>> res;
  boost::dynamic_bitset<> tree_mask;
  fano_coding_rec(vec, res, tree_mask);
  return res;
}

std::string add_suffix(const std::string &filename, const std::string &suffix) {
  std::filesystem::path path(filename);    // 1. Создаём объект path из строки
  std::string stem = path.stem().string(); // 2. Получаем имя без расширения
  std::string extension =
      path.extension().string();    // 3. Получаем расширение (включая точку)
  return stem + suffix + extension; // 4. Собираем обратно
}

void test_cod_dec(const std::string &bmp_img) {
  std::cout << "\n\n(e) Сжатие изображения " << bmp_img << std::endl;

  boost::gil::rgb8_image_t img_in;
  boost::gil::read_image(bmp_img, img_in, boost::gil::bmp_tag());
  auto view = boost::gil::const_view(img_in);

  auto raw_data = reinterpret_cast<const uint8_t *>(
      boost::gil::interleaved_view_get_raw_data(view));
  size_t total_pixels = view.width() * view.height();
  size_t total_channels = total_pixels * 3;
  auto data_end = raw_data + total_channels;

  std::cout << "Изображение: " << img_in.width() << "x" << img_in.height()
            << std::endl;

  // ========== ПОДГОТОВКА КОДИРОВОЧНЫХ ТАБЛИЦ С ЗАМЕРОМ ВРЕМЕНИ ==========
  auto start_prepare = std::chrono::high_resolution_clock::now();

  auto img_cmp_map_R = count_map(view.begin(), view.end(),
                                 [](auto pixel) -> int { return pixel[0]; });
  auto img_cmp_map_G = count_map(view.begin(), view.end(),
                                 [](auto pixel) -> int { return pixel[1]; });
  auto img_cmp_map_B = count_map(view.begin(), view.end(),
                                 [](auto pixel) -> int { return pixel[2]; });
  auto img_cmp_map =
      mergeMapsWithSum(img_cmp_map_R, img_cmp_map_G, img_cmp_map_B);

  auto future_haf_R = std::async(
      std::launch::async, [&]() { return haffman_coding(img_cmp_map_R); });
  auto future_haf_G = std::async(
      std::launch::async, [&]() { return haffman_coding(img_cmp_map_G); });
  auto future_haf_B = std::async(
      std::launch::async, [&]() { return haffman_coding(img_cmp_map_B); });
  auto future_haf = std::async(std::launch::async,
                               [&]() { return haffman_coding(img_cmp_map); });

  auto haf_R = future_haf_R.get();
  auto haf_G = future_haf_G.get();
  auto haf_B = future_haf_B.get();
  auto haf = future_haf.get();

  auto end_prepare = std::chrono::high_resolution_clock::now();
  auto time_prepare = std::chrono::duration_cast<std::chrono::microseconds>(
      end_prepare - start_prepare);

  // ========== КОДИРОВАНИЕ С ЗАМЕРОМ ВРЕМЕНИ ==========
  auto start_encode = std::chrono::high_resolution_clock::now();

  auto future_coded_R = std::async(std::launch::async, [&]() {
    return coding_form_map(view.begin(), view.end(), haf_R,
                           [](auto pixel) { return pixel[0]; });
  });
  auto future_coded_G = std::async(std::launch::async, [&]() {
    return coding_form_map(view.begin(), view.end(), haf_G,
                           [](auto pixel) { return pixel[1]; });
  });
  auto future_coded_B = std::async(std::launch::async, [&]() {
    return coding_form_map(view.begin(), view.end(), haf_B,
                           [](auto pixel) { return pixel[2]; });
  });
  auto future_coded = std::async(std::launch::async, [&]() {
    return coding_form_map(raw_data, data_end, haf);
  });

  auto coded_R = future_coded_R.get();
  auto coded_G = future_coded_G.get();
  auto coded_B = future_coded_B.get();
  auto coded = future_coded.get();

  auto end_encode = std::chrono::high_resolution_clock::now();
  auto time_encode = std::chrono::duration_cast<std::chrono::microseconds>(
      end_encode - start_encode);

  std::cout << "\n--- Декодирование и сравнение ---" << std::endl;

  // ========== Декодирование Interleaved ==========
  boost::gil::rgb8_image_t img_out(view.width(), view.height());
  auto out_view = boost::gil::view(img_out);
  auto *data_ptr = boost::gil::interleaved_view_get_raw_data(out_view);

  auto start_interleaved = std::chrono::high_resolution_clock::now();
  if (data_ptr) {
    prefix_decoding(coded.begin(), coded.end(), haf, data_ptr);
  }
  auto end_interleaved = std::chrono::high_resolution_clock::now();
  auto time_interleaved = std::chrono::duration_cast<std::chrono::microseconds>(
      end_interleaved - start_interleaved);

  // ========== Декодирование Planar ==========
  boost::gil::rgb8_image_t img_out_RGB(view.width(), view.height());
  auto out_view_RGB = boost::gil::view(img_out_RGB);

  std::vector<uint8_t> decoded_R(total_channels / 3),
      decoded_G(total_channels / 3), decoded_B(total_channels / 3);

  auto start_planar = std::chrono::high_resolution_clock::now();
  prefix_decoding(coded_R.begin(), coded_R.end(), haf_R, decoded_R.data());
  prefix_decoding(coded_G.begin(), coded_G.end(), haf_G, decoded_G.data());
  prefix_decoding(coded_B.begin(), coded_B.end(), haf_B, decoded_B.data());

  uint8_t *rgb_data = boost::gil::interleaved_view_get_raw_data(out_view_RGB);
  if (rgb_data) {
    size_t pixels_count = view.width() * view.height();
    for (size_t i = 0; i < pixels_count; ++i) {
      rgb_data[i * 3 + 0] = decoded_R[i];
      rgb_data[i * 3 + 1] = decoded_G[i];
      rgb_data[i * 3 + 2] = decoded_B[i];
    }
  }
  auto end_planar = std::chrono::high_resolution_clock::now();
  auto time_planar = std::chrono::duration_cast<std::chrono::microseconds>(
      end_planar - start_planar);

  // ========== Сохранение результатов ==========
  boost::gil::write_view(add_suffix(bmp_img, "_decoded"), out_view,
                         boost::gil::bmp_tag());
  boost::gil::write_view(add_suffix(bmp_img, "_decoded_planarRGB"),
                         out_view_RGB, boost::gil::bmp_tag());
  std::cout << "Изображения сохранены как " << add_suffix(bmp_img, "_decoded")
            << " и " << add_suffix(bmp_img, "_decoded_planarRGB") << std::endl;

  // ========== СТАТИСТИКА И СРАВНЕНИЕ ==========

  auto get_image_memory_size =
      [](const boost::gil::rgb8_image_t &img) -> size_t {
    return img.width() * img.height() * sizeof(boost::gil::rgb8_pixel_t);
  };

  auto size_img_in = get_image_memory_size(img_in);

  // Вычисляем общие размеры
  auto total_dec_RGB_bits = coded_R.size() + coded_G.size() + coded_B.size();
  auto total_dec_RGB_bytes = total_dec_RGB_bits / 8;

  printf(
      "\n-------------------------------------------------------------------");
  printf("\nЧистый размер картинки: %zu байт (%.2f КБ)\n", size_img_in,
         size_img_in / 1024.0);

  // ========== ВРЕМЯ ПОДГОТОВКИ И КОДИРОВАНИЯ ==========
  printf("\n-------------------------------------------------------------------"
         "\n");
  printf("| Время подготовки таблиц | %13lld мкс  | %13s |\n",
         time_prepare.count(), "");
  printf("| Время кодирования       | %13lld мкс  | %13s |\n",
         time_encode.count(), "");
  printf(
      "-------------------------------------------------------------------\n");

  // ========== ОСНОВНОЕ СРАВНЕНИЕ ==========
  printf("\n-------------------------------------------------------------------"
         "\n");
  printf(
      "|       Параметр        |   Interleaved      |     Planar         |\n");
  printf(
      "-------------------------------------------------------------------\n");

  // Размер сжатых данных
  printf("| Размер сжатых данных  | %13zu байт | %13zu байт |\n",
         coded.size() / 8, total_dec_RGB_bytes);

  // Средний размер канала
  auto avg_R = average_value(haf_R) / 8;
  auto avg_G = average_value(haf_G) / 8;
  auto avg_B = average_value(haf_B) / 8;
  auto avg = average_value(haf) / 8;
  printf("| Средний размер канала | %13.2f байт |R %4.2f G %4.2f B %4.2f|\n",
         (double)avg, (double)avg_R, (double)avg_G, (double)avg_B);

  // Степень сжатия
  double ratio_interleaved = size_img_in / (coded.size() / 8.0);
  double ratio_planar = size_img_in / (double)total_dec_RGB_bytes;
  printf("| Степень сжатия (ratio)| %13.2f x    | %13.2f x    |\n",
         ratio_interleaved, ratio_planar);

  // Экономия памяти
  double saving_interleaved = (1 - (coded.size() / 8.0) / size_img_in) * 100;
  double saving_planar = (1 - total_dec_RGB_bytes / (double)size_img_in) * 100;
  printf("| Экономия памяти       | %13.1f %%    | %13.1f %%    |\n",
         saving_interleaved, saving_planar);

  // Время декодирования
  printf("| Время декодирования   | %13lld мкс  | %13lld мкс  |\n",
         time_interleaved.count(), time_planar.count());

  // Скорость декодирования (МБ/с)
  double speed_interleaved =
      (size_img_in / 1024.0 / 1024.0) / (time_interleaved.count() / 1000000.0);
  double speed_planar =
      (size_img_in / 1024.0 / 1024.0) / (time_planar.count() / 1000000.0);
  printf("| Скорость декодирования| %13.2f МБ/с | %13.2f МБ/с |\n",
         speed_interleaved, speed_planar);

  // Общее время (подготовка + кодирование + декодирование)
  auto time_encoding_total = time_prepare + time_encode;
  auto time_interleaved_total = time_encoding_total + time_interleaved;
  auto time_planar_total = time_encoding_total + time_planar;

  printf(
      "-------------------------------------------------------------------\n");
  printf("| Общее время (с кодир.)| %13lld мкс  | %13lld мкс  |\n",
         time_interleaved_total.count(), time_planar_total.count());
  printf(
      "-------------------------------------------------------------------\n");

  printf("\n Сравнение завершено \n");
}

// Структура для хранения RLE пары (символ, количество)
struct RLEToken {
  char character;
  int count;

  RLEToken(char c, int cnt) : character(c), count(cnt) {}
};

// Функция кодирования строки в RLE
std::vector<RLEToken> encodeRLE(const std::string &input) {
  std::vector<RLEToken> result;

  if (input.empty())
    return result;

  char current_char = input[0];
  int count = 1;

  for (size_t i = 1; i < input.length(); ++i) {
    if (input[i] == current_char &&
        count < 255) { // Ограничение на максимальное количество
      count++;
    } else {
      result.emplace_back(current_char, count);
      current_char = input[i];
      count = 1;
    }
  }

  // Добавляем последнюю группу
  result.emplace_back(current_char, count);

  return result;
}

// Функция декодирования RLE обратно в строку
std::string decodeRLE(const std::vector<RLEToken> &tokens) {
  std::string result;

  for (const auto &token : tokens) {
    result.append(token.count, token.character);
  }

  return result;
}

// Функция для вывода RLE последовательности
void printRLE(const std::vector<RLEToken> &tokens) {
  for (const auto &token : tokens) {
    std::cout << "(" << token.character << ", " << token.count << ") ";
  }
  std::cout << std::endl;
}
