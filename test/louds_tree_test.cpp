#include "sdsl/suffix_trees.hpp"
#include "sdsl/louds_tree.hpp"
#include "gtest/gtest.h"

using namespace sdsl;

namespace
{
louds_tree<> make_tree(const std::string& text)
{
    cst_sct3<> cst;
    construct_im(cst, text, 1);
    typedef cst_bfs_iterator<cst_sct3<>> iterator;
    return louds_tree<>(cst, iterator(&cst, cst.root()), iterator(&cst, cst.root(), true, true));
}

TEST(louds_tree_test, swap)
{
    auto a = make_tree("abcd");
    auto b = make_tree("aaaa");
    a.swap(b);

    ASSERT_EQ(2u, a.degree(a.root()));
    auto child = a.child(a.root(), 2);
    ASSERT_EQ(2u, a.degree(child));
    ASSERT_EQ(child, a.parent(a.child(child, 1)));
    ASSERT_EQ(5u, b.degree(b.root()));
    ASSERT_EQ(b.root(), b.parent(b.child(b.root(), 5)));
}
}

int main(int argc, char** argv)
{
    ::testing::InitGoogleTest(&argc, argv);
    return RUN_ALL_TESTS();
}
