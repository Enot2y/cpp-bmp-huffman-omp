#pragma once

#include <map>
#include <vector>
#include <queue>

#include <boost/dynamic_bitset.hpp>

template<typename T>
std::map<T, boost::dynamic_bitset<>> haffman_coding(const std::map<T, int>& map_count) {
    struct node
    {
        const int node_sum;
        const std::pair<const T, int>* data;
        node* lt;
        node* rt;

        node(const std::pair<const T, int>* in, node* l = nullptr, node* r = nullptr) : node_sum(in->second), data(in), lt(l), rt(r) {}
        node(const int sum, node* l, node* r, const std::pair<const T, int>* in = nullptr) : node_sum(sum), lt(l), rt(r), data(in) {}

        ~node() {
            if (lt) delete lt;
            if (rt) delete rt;
        }

        void get_haf_coding(std::map<T, boost::dynamic_bitset<>>& map_in, boost::dynamic_bitset<> mask) {
            if (data) {
                map_in[data->first] = mask;
                return;
            }
            mask.push_front(0);
            lt->get_haf_coding(map_in, mask);
            mask.set(0, 1);
            rt->get_haf_coding(map_in, mask);
        }
    };

    struct compare {
        bool operator()(const node* a, const node* b) const {
            return a->node_sum > b->node_sum;
        }
    };

    std::map<T, boost::dynamic_bitset<>> res;
    std::priority_queue<node*, std::vector<node*>, compare> tree_construct;

    for (const auto& t : map_count) tree_construct.push(new node(&t));

    while (tree_construct.size() != 1) {
        node* left = tree_construct.top(); tree_construct.pop();
        node* right = tree_construct.top(); tree_construct.pop();
        node* parent = new node(left->node_sum + right->node_sum, left, right);
        tree_construct.push(parent);
    }

    tree_construct.top()->get_haf_coding(res, boost::dynamic_bitset<>());
    delete tree_construct.top();
    return res;
}