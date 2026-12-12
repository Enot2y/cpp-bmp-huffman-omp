#include "classes.h"

using namespace std;

std::string rle_encode_string(const std::string &input) {
  if (input.empty())
    return "";

  std::string result;
  char current = input[0];
  int count = 1;

  for (size_t i = 1; i < input.length(); ++i) {
    if (input[i] == current) {
      count++;
    } else {
      result += current;
      result += std::to_string(count);
      current = input[i];
      count = 1;
    }
  }

  result += current;
  result += std::to_string(count);

  return result;
}

std::string rle_decode_string(const std::string &encoded) {
  std::string result;

  for (size_t i = 0; i < encoded.length();) {
    char ch = encoded[i];
    i++;

    int count = 0;
    while (i < encoded.length() &&
           std::isdigit(static_cast<unsigned char>(encoded[i]))) {
      count = count * 10 + (encoded[i] - '0');
      i++;
    }

    if (count == 0)
      count = 1;
    result.append(count, ch);
  }

  return result;
}
int main() {

  typedef boost::multiprecision::cpp_rational rational;
  typedef boost::dynamic_bitset<> bitset;
  namespace gil = boost::gil;

  string name("InformationTheoryAndDataCompression");
  auto count_dict = count_map(
      name.begin(), name.end(),
      [](char c) { return (char)std::tolower(static_cast<unsigned char>(c)); },
      [](char c) {
        unsigned char uc = static_cast<unsigned char>(c);
        return !std::isspace(uc) && !std::isdigit(uc);
      });
  map<char, rational> chance_dict;
  cout << "======Лабораторная 1======" << endl;
  cout << name << endl;
  for (const auto &s :
       sort_map(count_dict, [](int a, int b) { return a > b; })) {
    chance_dict[s.first] = rational(s.second, name.length());
    cout << s.first << " - кол-во: " << s.second
         << " вероятность: " << chance_dict[s.first] << endl;
  }

  rational t(0, 1);
  for (auto s : chance_dict) {
    t += s.second;
  }
  cout << "проверка вероятности : " << t << endl;
  cout << "\n(a)Энтропия: " << entropy(chance_dict) << endl;

  cout << "\n(b) Равномерный код: " << endl;
  auto uni_coding_dict = uniform_coding(chance_dict);
  bitset res_uniform =
      coding_form_map(name.begin(), name.end(), uni_coding_dict, [](char c) {
        return (char)std::tolower(static_cast<unsigned char>(c));
      });
  show_map(uni_coding_dict, cout);
  cout << "равномерно закодированное: " << res_uniform << endl;
  cout << "длина: " << res_uniform.size() << " бит" << endl;
  cout << "декодирование: ";
  prefix_decoding(res_uniform.begin(), res_uniform.end(), uni_coding_dict,
                  ostream_iterator<char>(cout, ""));

  cout << "\n\n(c) Код Фано: " << endl;
  auto fano_coding_dict = fano_coding(chance_dict);
  bitset res_fano =
      coding_form_map(name.begin(), name.end(), fano_coding_dict, [](char c) {
        return (char)std::tolower(static_cast<unsigned char>(c));
      });
  rational average_coding_size = average_value(fano_coding_dict);
  show_map(fano_coding_dict, cout);
  cout << "Код Фано: " << res_fano << endl;
  cout << "длина: " << res_fano.size() << " бит" << endl;
  cout << "средняя длина символа - " << average_coding_size << " ( ~ "
       << average_coding_size.convert_to<double>() << ")" << endl;
  cout << "декодирование: ";
  prefix_decoding(res_fano.begin(), res_fano.end(), fano_coding_dict,
                  ostream_iterator<char>(cout, ""));

  string name_low("informationtheoryanddatacompression");
  cout << "\n\n(d) RLE + Хаффман: " << endl;

  // RLE кодирование
  string encoded_RLE = rle_encode_string(name_low);
  auto encoded_RLE_count = count_map(encoded_RLE.begin(), encoded_RLE.end());
  auto haf_encoded_RLE = haffman_coding(encoded_RLE_count);
  bitset res_rle_haf =
      coding_form_map(encoded_RLE.begin(), encoded_RLE.end(), haf_encoded_RLE);
  show_map(haf_encoded_RLE, cout);
  cout << "RLE + Код Хаффмана: " << res_rle_haf << endl;
  cout << "длина: " << res_rle_haf.size() << " бит" << endl;
  auto average_coding_size_rle = average_value(haf_encoded_RLE);
  cout << "средняя длина символа - " << average_coding_size_rle << " ( ~ "
       << average_coding_size_rle.convert_to<double>() << ")" << endl;
  cout << "декодирование: ";

  vector<char> decoded_rle_chars;
  auto it = prefix_decoding(res_rle_haf.begin(), res_rle_haf.end(),
                            haf_encoded_RLE, back_inserter(decoded_rle_chars));

  string decoded_rle_string(decoded_rle_chars.begin(), decoded_rle_chars.end());
  cout << "\nПромежуточная RLE-строка: " << decoded_rle_string << endl;

  string final_decoded = rle_decode_string(decoded_rle_string);
  cout << "Финальная строка: " << final_decoded << endl;

  cout << "\n\n(d) Код Хаффмана: " << endl;
  auto haf_coding_dict = haffman_coding(count_dict);
  bitset res_haf =
      coding_form_map(name.begin(), name.end(), haf_coding_dict, [](char c) {
        return (char)std::tolower(static_cast<unsigned char>(c));
      });
  average_coding_size = average_value(haf_coding_dict);
  show_map(haf_coding_dict, cout);
  cout << "Код Хаффмана: " << res_haf << endl;
  cout << "длина: " << res_haf.size() << " бит" << endl;
  cout << "средняя длина символа - " << average_coding_size << " ( ~ "
       << average_coding_size.convert_to<double>() << ")" << endl;
  cout << "декодирование: ";
  prefix_decoding(res_haf.begin(), res_haf.end(), haf_coding_dict,
                  ostream_iterator<char>(cout, ""));

  // img
  test_cod_dec("House.bmp");
  test_cod_dec("Airplane.bmp");
  test_cod_dec("Mandrill.bmp");
  test_cod_dec("Tree.bmp");

  return 0;
}
