
use clap::Parser;
use core::cmp::min;
use std::cell::Cell;
use std::cmp::Ordering;
use std::collections::HashMap;
use std::fs::File;
use std::ffi::OsStr;
use std::path::Path;
use std::io::{Write, BufReader, BufWriter};
use std::usize;
use std::time::Instant;
use seq_io::fasta::{Position, Reader, Record};
use zstd::stream::read::Decoder;

#[derive(Parser, Debug)]
#[command(author, version, about, long_about = None)]
struct Args {
    ///Input file 
    #[arg(short, long, default_value_t=String::from(""))]
    input_file: String,
    ///Output directory
    #[arg(short, long, default_value_t = String::from(""))]
    out_dir: String,
    ///Number of expected k-mers
    #[arg(short = 'N', long, default_value_t = 1_000_000)]
    nb_elem: usize,
}

fn main(){
    let args = Args::parse();
    
    let output_dir = args.out_dir;
    let input_file = args.input_file;
    let mut left_vec: Vec<(u64, u32, usize)> = Vec::new();
    let mut right_vec: Vec<(u64, u32, usize)> = Vec::new(); 

    
    let now = Instant::now();
    let mut id_vec = read_fasta(&input_file, &mut left_vec, &mut right_vec);
    let elapsed = now.elapsed();
    println!("Filling map took: {:.2?} seconds.", elapsed);
    left_vec.sort_by(|a, b| {
        match a.0.cmp(&b.0){
            Ordering::Equal => {
                a.1.cmp(&b.1)
            }
            v => {v}
        }
    });
    right_vec.sort_by(|a, b| {
        match a.0.cmp(&b.0){
            Ordering::Equal => {
                a.1.cmp(&b.1)
            }
            v => {v}
        }
    });
    let now = Instant::now();
    println!("Starting to compute weighted simplitigs links");
    compute_simplitigs(&mut left_vec, &mut right_vec, &output_dir, &input_file, &mut id_vec);
    let elapsed = now.elapsed();
    println!("Construction of simplitig links took: {:.2?} seconds.", elapsed);
}

//READS FASTA FILE.
// CREATES L/R DATASTRUCTURE WITH (KMER, ABUNDANCE, UNITIG ID)
// RETURNS VEC(ID, POS IN FASTA)
fn read_fasta(filename: &str, left_vec: &mut Vec<(u64, u32, usize)>, right_vec: &mut Vec<(u64, u32, usize)>) -> Vec<(usize, Position, Cell<bool>)>{
    let extension = get_extension_from_filename(filename).unwrap();

    let mut id_vec: Vec<(usize, Position, Cell<bool>)> = Vec::new();
    let file = File::open(filename).unwrap();
    let reader = BufReader::new(file);
    let mut fa_reader: Reader<_>;
    println!("{}", extension);
    if extension == "fa" || extension == "fna" || extension == "fasta" {
        fa_reader = Reader::new(reader);
    }else{
        println!("Error, file extension not handled.");
        std::process::exit(1);
    }
    let mut curr_pos = Position::new(0, 0);
    while let Some(record) = fa_reader.next(){
        let record = record.unwrap();
        let id: usize = record.id().unwrap().parse().unwrap();
        let first_kmer = str2num(&record.seq()[..30]);
        let canon_first = canonical(first_kmer);
        let last_kmer = str2num(&record.seq()[record.seq().len()-30..]);
        let canon_last = canonical(last_kmer);
        let header = String::from_utf8(record.head().to_vec()).unwrap();
        let parts = header.split(':').collect::<Vec<&str>>();
        let abund = parts.get(6).unwrap().split('.').collect::<Vec<&str>>().get(0).unwrap().parse::<u32>().unwrap().clone();
        curr_pos = fa_reader.position().unwrap().clone();
        if first_kmer == canon_first{
            left_vec.push((first_kmer, abund, id));
        }else{
            right_vec.push((canon_first, abund, id));
        }
        if last_kmer == canon_last{
            right_vec.push((last_kmer, abund, id));
        }else{
            left_vec.push((canon_last, abund, id));
        }
        id_vec.push((id, curr_pos, Cell::new(false)));
    }
    id_vec
}

fn get_extension_from_filename(filename: &str) -> Option<&str> {
    Path::new(filename)
        .extension()
        .and_then(OsStr::to_str)
}

fn compute_simplitigs(left_vec: &mut Vec<(u64, u32, usize)>, right_vec: &mut Vec<(u64, u32, usize)>, output_dir: &String, input_file: &String, id_vec: &mut Vec<(usize, Position, Cell<bool>)>){
    println!("Simplitigs computation in progress...");
    let time_simpli = Instant::now();
    let mut out_f = BufWriter::new(File::create(output_dir.clone()+"weighted_simplitigs.txt").expect("unable to create file"));
    
    let mut fa_reader_left = Reader::new(BufReader::new(File::open(input_file).unwrap()));
    let mut fa_reader_right = Reader::new(BufReader::new(File::open(input_file).unwrap()));
    let mut index_left = 0_usize;
    let mut index_right = 0_usize;
    let mut simpli_map = HashMap::new();
    println!("LEFT LEN: {}, RIGHT LEN: {}", left_vec.len(), right_vec.len());
    while index_left < left_vec.len() && index_right < right_vec.len(){

        let curr_left = left_vec.get(index_left).unwrap();
        let curr_right = right_vec.get(index_right).unwrap();
        if curr_left.0 == curr_right.0{

            println!("INDEX LEFT: {index_left}, INDEX RIGHT: {index_right}");
            
            let left_pos = id_vec.get(curr_left.2).unwrap();
            let right_pos = id_vec.get(curr_right.2).unwrap();
            fa_reader_left.seek(&left_pos.1);
            let left_unitig = fa_reader_left.next().unwrap().unwrap();
            //let left_unitig = str2num(&String::from_utf8(fa_reader.next().unwrap().unwrap().seq().to_vec()).unwrap());
            fa_reader_right.seek(&right_pos.1);
            let right_unitig = fa_reader_right.next().unwrap().unwrap();
            //let right_unitig = str2num(&String::from_utf8(fa_reader.next().unwrap().unwrap().seq().to_vec()).unwrap());
            let mut simplitig = Vec::new();


            let rc_left_unitig = reverse_complement(left_unitig.seq());
            let rc_right_unitig = reverse_complement(right_unitig.seq());
            // println!("LEFT UNITIG: {}", String::from_utf8(left_unitig.seq().to_vec()).unwrap());
            // println!("RIGHT UNITIG: {}", String::from_utf8(right_unitig.seq().to_vec()).unwrap());
            // println!("RC RIGHT UNITIG: {}", String::from_utf8(rc_right_unitig.clone()).unwrap());
            // println!("RC LEFT UNITIG: {}", String::from_utf8(rc_left_unitig.clone()).unwrap());
            if left_unitig.seq()[0..30] == right_unitig.seq()[right_unitig.seq().len() - 30..] {
                simplitig = right_unitig.seq()[..right_unitig.seq().len() - 30].to_vec();
                simplitig.extend_from_slice(&left_unitig.seq());
            }else if right_unitig.seq()[0..30] == left_unitig.seq()[left_unitig.seq().len() - 30..] {
                simplitig = left_unitig.seq()[..left_unitig.seq().len() - 30].to_vec();
                simplitig.extend_from_slice(&right_unitig.seq());
            }else if left_unitig.seq()[left_unitig.seq().len()-30..] == rc_right_unitig[0..30] {
                simplitig = left_unitig.seq()[..left_unitig.seq().len() - 30].to_vec();
                simplitig.extend_from_slice(&rc_right_unitig);
            }else if right_unitig.seq()[0..30] == rc_left_unitig[rc_left_unitig.len() - 30..] {
                simplitig = rc_left_unitig[..rc_left_unitig.len() - 30].to_vec();
                simplitig.extend_from_slice(&right_unitig.seq());
            }
            // println!("SIMPLITIG: {}", String::from_utf8(simplitig.to_vec()).unwrap());
            // let mut input = String::new();
            // std::io::stdin().read_line(&mut input).expect("error: unable to read user input");
            simpli_map.entry(left_pos.0)
                      .and_modify(|simplitigs: &mut Vec<_>| simplitigs.push(simplitig.clone()))
                      .or_insert(Vec::from([simplitig]));
            id_vec[curr_right.2] = (left_pos.0, right_pos.1.clone(), Cell::new(true));
            id_vec[curr_left.2].2.set(true);
            index_left += 1;
            index_right += 1;
        }else if curr_left.0 < curr_right.0 {
            let left_pos = id_vec.get(curr_left.2).unwrap();
            if !left_pos.2.get(){
                fa_reader_left.seek(&left_pos.1);
                let left_unitig = fa_reader_left.next().unwrap().unwrap();
                if String::from_utf8(left_unitig.seq().to_vec()).unwrap().len() < 31{
                    println!("SIMPLI: {}", String::from_utf8(left_unitig.seq().to_vec()).unwrap());
                }
                let mut to_write = String::from(">\n");
                to_write.push_str(&String::from_utf8(left_unitig.seq().to_vec()).unwrap());
                to_write += "\n";
                out_f.write_all(to_write.as_bytes());
                //simpli_map.entry(left_pos.0)
                //          .and_modify(|simplitigs: &mut Vec<_>| simplitigs.push(left_unitig.seq().to_vec()))
                //          .or_insert(Vec::from([left_unitig.seq().to_vec()]));
                left_pos.2.set(true);
            }
            index_left += 1;
        }else {
            let right_pos = id_vec.get(curr_right.2).unwrap();
            if !right_pos.2.get() {
                fa_reader_right.seek(&right_pos.1);
                let right_unitig = fa_reader_right.next().unwrap().unwrap();
                if String::from_utf8(right_unitig.seq().to_vec()).unwrap().len() < 31{
                    println!("SIMPLI: {}", String::from_utf8(right_unitig.seq().to_vec()).unwrap());
                }
                let mut to_write = String::from(">\n");
                to_write.push_str(&String::from_utf8(right_unitig.seq().to_vec()).unwrap());
                to_write += "\n";
                out_f.write_all(to_write.as_bytes());
                //simpli_map.entry(right_pos.0)
                //          .and_modify(|simplitigs: &mut Vec<_>| simplitigs.push(right_unitig.seq().to_vec()))
                //          .or_insert(Vec::from([right_unitig.seq().to_vec()]));
                right_pos.2.set(true);
            }
            index_right += 1;
        }
    }
    //TODO THIS IS GOOD BUT NEED TO HANDLE IF UNITIG HAS ALREADY BEEN SEEN OR NOT.
    // MAYBE TWO BOOL? ONE LEFT ONE RIGHT ?
    if index_left < left_vec.len(){
        //println!("coucou");
        for i in index_left..left_vec.len(){
            let curr_left = left_vec.get(i).unwrap();
            let left_pos = id_vec.get(curr_left.2).unwrap();
            if !left_pos.2.get(){
                fa_reader_left.seek(&left_pos.1);
                let left_unitig = fa_reader_left.next().unwrap().unwrap();
                // let mut to_write = String::from(">\n");
                // to_write.push_str(&String::from_utf8(left_unitig.seq().to_vec()).unwrap());
                // to_write += "\n";
                // out_f.write_all(to_write.as_bytes());
                simpli_map.entry(left_pos.0)
                        .and_modify(|simplitigs: &mut Vec<_>| simplitigs.push(left_unitig.seq().to_vec()))
                        .or_insert(Vec::from([left_unitig.seq().to_vec()]));
                left_pos.2.set(true);
            }
        }
    }else if index_right < right_vec.len() {
        //println!("coucou right");
        for i in index_right..right_vec.len(){

            let curr_right = right_vec.get(i).unwrap();
            let right_pos = id_vec.get(curr_right.2).unwrap();
            if !right_pos.2.get(){
                fa_reader_right.seek(&right_pos.1);
                let right_unitig = fa_reader_right.next().unwrap().unwrap();
                // let mut to_write = String::from(">\n");
                // to_write.push_str(&String::from_utf8(right_unitig.seq().to_vec()).unwrap());
                // to_write += "\n";
                // println!("WRITTING LONELY UNITIG: {to_write}");
                // let mut input = String::new();
                // std::io::stdin().read_line(&mut input).expect("error: unable to read user input");
                // out_f.write_all(to_write.as_bytes());
                simpli_map.entry(right_pos.0)
                        .and_modify(|simplitigs: &mut Vec<_>| simplitigs.push(right_unitig.seq().to_vec()))
                        .or_insert(Vec::from([right_unitig.seq().to_vec()]));

                right_pos.2.set(true);
            }
        }
    }
    for elem in simpli_map{
        println!("ID: {}", elem.0);
        let mut to_write = String::from(">\n");
        if elem.1.len() != 1{
            let mut index = 1_usize;
            let mut simplitig = elem.1.get(0).unwrap().to_vec();
            while index < elem.1.len(){
                if String::from_utf8(simplitig.to_vec()).unwrap().len() < 31{
                    println!("SIMPLI: {}", String::from_utf8(simplitig.to_vec()).unwrap());
                }
                let second_simplitig = elem.1.get(index).unwrap();
                let rc_simplitig = reverse_complement(&simplitig.clone());
                let rc_second_simplitig = reverse_complement(&second_simplitig);
                if simplitig[0..30] == second_simplitig[second_simplitig.len()-30..]{
                    //println!("a");
                    simplitig = second_simplitig[..second_simplitig.len()-30].to_vec();
                    simplitig.extend_from_slice(&simplitig.clone());
                }else if second_simplitig[0..30] == simplitig[simplitig.len() - 30..] {
                    //println!("b");
                    simplitig = simplitig[..simplitig.len() - 30].to_vec();
                    simplitig.extend_from_slice(&second_simplitig);
                }else if simplitig[simplitig.len()-30..] == rc_second_simplitig[0..30] {
                    //println!("c");
                    simplitig = simplitig[..simplitig.len() - 30].to_vec();
                    simplitig.extend_from_slice(&rc_second_simplitig);
                }else if second_simplitig[0..30] == rc_simplitig[rc_simplitig.len() - 30..] {
                    //println!("d");
                    simplitig = rc_simplitig[..rc_simplitig.len() - 30].to_vec();
                    simplitig.extend_from_slice(&second_simplitig);
                }else{
                    //println!("e");
                    to_write += &String::from_utf8(simplitig).unwrap();
                    to_write += "\n";
                    //println!("SIMPLITIG: {to_write}");
                    out_f.write_all(to_write.as_bytes());
                    to_write = String::from(">\n");
                    simplitig = second_simplitig.to_vec();
                }
                index += 1;
            }

            println!("INDEX = {index}");
        }else{
            //println!("zsh");
            to_write.push_str(&String::from_utf8(elem.1.get(0).unwrap().to_vec()).unwrap());
            to_write += "\n";
            //println!("SIMPLITIG: {to_write}");
            out_f.write_all(to_write.as_bytes());
            to_write = String::from(">\n");
        }
        /*if !to_write.contains('A') || !to_write.contains('T') || !to_write.contains('C') || !to_write.contains('G') {
            println!("WTF");
            println!("SIMPLITIG: {}", String::from_utf8(elem.1.get(0).unwrap().to_vec()).unwrap());
            println!("SIZE: {}", elem.1.len());
            let mut input = String::new();
            std::io::stdin().read_line(&mut input).expect("error: unable to read user input");
        }*/
        
        out_f.flush();
    }
    /*
    let mut kmer_iterator_first = first_kmer_map.iter();
    let mut kmer_iterator_last = last_kmer_map.iter();
    while let Some(first_kv) = kmer_iterator_first.next(){
        let last_kv = kmer_iterator_last.next().unwrap();

        let mut simplitig = Vec::new();
        simplitig.push(first_kv.1.0.clone());
        let mut forward = true;
        let mut backward = true;
        if !first_kv.1.2.get() && !last_kv.1.2.get(){
            first_kv.1.2.set(true);
            last_kv.1.2.set(true);
            println!("Extending forward...");
            forward = extend_forward(&RawKmer::<K, KT>::from_int(*last_kv.0), first_kmer_map, &mut simplitig);
            println!("Extending backward...");
            backward = extend_backward(&RawKmer::<K, KT>::from_int(*first_kv.0), last_kmer_map, &mut simplitig);
        }else if !first_kv.1.2.get(){
            first_kv.1.2.set(true);
            println!("Extending backward...");
            backward = extend_backward(&RawKmer::<K, KT>::from_int(*first_kv.0), last_kmer_map, &mut simplitig);
        }else if !last_kv.1.2.get(){
            last_kv.1.2.set(true);
            println!("Extending forward...");
            forward = extend_forward(&RawKmer::<K, KT>::from_int(*last_kv.0), first_kmer_map, &mut simplitig);
        }
        let mut cpt = 1;
        out_f.write_all(b">\n");
        for elem in &simplitig{
            //println!("POS IN FILE: {}", elem.line());
            //println!("COUNTER: {cpt}");
            //println!("SIMPLITIG LEN : {}", simplitig.len());
            fa_reader.seek(&elem);
            let sequence = fa_reader.next().unwrap().unwrap();
            let size = sequence.seq().len();
            if cpt < simplitig.len(){
                println!("REMOVED: {}", String::from_utf8(sequence.seq()[size-K+1..].to_vec()).unwrap());
                println!("{}", String::from_utf8(sequence.seq()[..size-K+1].to_vec()).unwrap());
                out_f.write_all(&sequence.seq()[..size-K+1]);
            }else {
                println!("OVERLAP: {}", String::from_utf8(sequence.seq()[..K-1].to_vec()).unwrap());
                out_f.write_all(sequence.seq());
            }
            println!("SEQUENCE: {}", String::from_utf8(sequence.seq().to_vec()).unwrap());
            println!("SEQUENCE SIZE: {}", sequence.seq().len());
            println!("SEQUENCE SIZE - K: {}", sequence.seq().len() - K);
            cpt += 1;
        }
        //println!("NEW SIMPLITIG");
        let mut input = String::new();
        std::io::stdin().read_line(&mut input).expect("error: unable to read user input");
        out_f.write_all(b"\n");
    }
     */
    out_f.flush();
    let fin_simpli = time_simpli.elapsed();
    println!("Construction of simplitig links took: {:.2?} seconds.", fin_simpli);
}


//FORWARD EXTENSION FOR SIMPLITIG CREATION.
//CHOOSES SUCCESSORS BY TAKING THE KMER WITH THE HIGHEST ABUNDANCE.
/*fn extend_forward(curr_kmer: &RawKmer<K, KT>, kmer_map:  &HashMap<KT, VALUES>, simplitig: &mut Vec<Position>) -> bool{
    let mut weight = 0;
    let mut candidate: &VALUES = &(Position::new(0, 0), 0_usize, Cell::new(false), false);
    let mut found = false;
    for succs in curr_kmer.successors(){
        let canon = succs.canonical();
        if kmer_map.contains_key(&canon.to_int()){
            if weight < kmer_map.get(&canon.to_int()).unwrap().1 && !kmer_map.get(&canon.to_int()).unwrap().2.get() && !kmer_map.get(&canon.to_int()).unwrap().3{
                weight = kmer_map.get(&canon.to_int()).unwrap().1;
                candidate = kmer_map.get(&canon.to_int()).unwrap();
                found = true;
            }
        }
    }
    if found{
        simplitig.push(candidate.0.clone());
        candidate.2.set(true);
        return true;
    }
    false
}


//BACKWARD EXTENSION FOR SIMPLITIG CREATION.
//CHOOSES PREDECESSORS BY TAKING THE KMER WITH THE HIGHEST ABUNDANCE.
fn extend_backward(curr_kmer: &RawKmer<K, KT>, kmer_map:  &HashMap<KT, VALUES>, simplitig: &mut Vec<Position>) -> bool{
    let mut weight = 0;
    let mut candidate: &VALUES = &(Position::new(0, 0), 0_usize, Cell::new(false), false);
    let mut found = false;
    //println!("CURR KMER: {}", num2str(curr_kmer.to_int()));
    for preds in curr_kmer.predecessors(){
        let canon = preds.canonical();
        if kmer_map.contains_key(&canon.to_int()){
            if weight < kmer_map.get(&canon.to_int()).unwrap().1 && !kmer_map.get(&canon.to_int()).unwrap().2.get() && kmer_map.get(&canon.to_int()).unwrap().3{
                candidate = kmer_map.get(&canon.to_int()).unwrap();
                weight = candidate.1;
                found = true;
                //println!("CANDIDAT: {}", num2str(canon.to_int()));
            }
        }
    }
    if found{
        simplitig.insert(0, candidate.0.clone());
        candidate.2.set(true);
        return true;
    }
    false
}*/

fn reverse_complement(seq: &[u8]) -> Vec<u8> {
    seq.iter()
        .rev()
        .map(|&base| match base {
            b'A' => b'T',
            b'T' => b'A',
            b'C' => b'G',
            b'G' => b'C',
            _ => base, // Handle other characters or throw an error
        })
        .collect()
}

fn rc_int(seq: u64) -> u64{
    let mut rc = !seq.swap_bytes();
    rc = (rc >> 4 & 0x0F0F_0F0F_0F0F_0F0F) | (rc & 0x0F0F_0F0F_0F0F_0F0F) << 4;
    rc = (rc >> 2 & 0x3333_3333_3333_3333) | (rc & 0x3333_3333_3333_3333) << 2;
    rc >> (2 * (32 - 31))
}

fn canonical(kmer: u64) -> u64{
    let rc = rc_int(kmer);
    min(kmer, rc)
}

fn str2num(seq: &[u8]) -> u64{
    let mut result: u64 = 0;
    for nuc in seq{
        if let Some(base) = nuc2int(nuc){
            result = (result << 2) | base;
        }
    }
    result
}

fn nuc2int(b: &u8) -> Option<u64>{
     match b {
                b'A' | b'C' | b'G' | b'T' => Some(((b / 3 - 1) % 4) as u64),
                _ => None,
            }
}

fn num2str(seq: u64, k: usize) -> Vec<u8>{
    let mut res = Vec::with_capacity(k);
    for i in 0..k{
        let nuc = (seq >> (2 * (k - 1 - i))) & 0b11;
        res.push(int2nuc(nuc));
    }
    res
}

fn int2nuc(b: u64) -> u8{
    const BASE_LOOKUP: [u8; 4] = [b'A', b'C', b'G', b'T'];
    BASE_LOOKUP[b as usize]
}