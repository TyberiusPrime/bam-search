use bio::data_structures::interval_tree::IntervalTree;

mod chunked_genome;
pub mod output;
pub mod query;
pub mod search;

#[repr(u8)]
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Strand {
    Forward,
    Reverse,
    Unstranded,
}

pub type OurTree = IntervalTree<u32, (u32, Strand)>;
