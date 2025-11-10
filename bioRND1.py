import streamlit as st
import pandas as pd
import re
import os
import requests
from Bio.SeqUtils import ProtParam
from io import BytesIO

# 配置页面设置
st.set_page_config(page_title="蛋白信息查询系统", layout="wide")

# 密码配置

PASSWORD = st.secrets["PROTEIN_APP_PASSWORD"]



def check_password():
    """检查密码的函数"""
    # 初始化session state
    if "password_correct" not in st.session_state:
        st.session_state.password_correct = False
    
    # 如果已经验证通过，直接返回True
    if st.session_state.password_correct:
        return True
    
    # 否则显示登录界面
    st.markdown("""
    <style>
    .login-container {
        max-width: 400px;
        margin: 100px auto;
        padding: 30px;
        border: 1px solid #ddd;
        border-radius: 10px;
        background-color: #f9f9f9;
    }
    </style>
    """, unsafe_allow_html=True)
    
    st.markdown('<div class="login-container">', unsafe_allow_html=True)
    
    st.title(" 蛋白信息查询系统")
    st.markdown("---")
    
    st.info("请输入访问密码以继续使用系统")
    
    password = st.text_input("访问密码:", type="password", placeholder="请输入密码...")
    
    col1, col2, col3 = st.columns([1, 1, 1])
    with col2:
        login_button = st.button("🚪 登录", use_container_width=True)
    
    if login_button:
        if password == PASSWORD:
            st.session_state.password_correct = True
            st.success("✅ 登录成功！")
            st.rerun()
        else:
            st.error("❌ 密码错误，请重试")
    
    st.markdown('</div>', unsafe_allow_html=True)
    
    return False
def load_data():
    """加载两个数据文件 - 使用相对路径"""
    try:
        # 方案A：相对路径（文件放在app同目录）
        file1_path = "RND_info.xlsx"
        file2_path = "biolengend_info.xlsx"
        
        df1 = pd.read_excel(file1_path)
        df2 = pd.read_excel(file2_path)
        
        return df1, df2
        
    except Exception as e:
        st.error(f"加载数据文件失败: {e}")
        # 返回空DataFrame避免应用崩溃
        return pd.DataFrame(), pd.DataFrame()

def clean_protein_name(name):
    """清理蛋白名称，去除额外描述"""
    if pd.isna(name):
        return ""
    name = str(name).strip()
    # 去除括号内的描述
    name = re.sub(r'\(.*?\)', '', name)
    # 去除其他常见描述
    name = re.sub(r'\bcarrier-free\b', '', name, flags=re.IGNORECASE)
    name = re.sub(r'\bRecombinant\b', '', name, flags=re.IGNORECASE)
    name = re.sub(r'\bHuman\b', '', name, flags=re.IGNORECASE)
    name = re.sub(r'\bMouse\b', '', name, flags=re.IGNORECASE)
    name = re.sub(r'\s+', ' ', name)  # 合并多个空格
    return name.strip()

def matches_protein_pattern(search_name, target_name):
    """检查目标蛋白名称是否匹配搜索模式"""
    if pd.isna(target_name) or pd.isna(search_name):
        return False
    
    search_name = str(search_name).strip()
    target_name = str(target_name).strip()
    
    # 如果完全匹配
    if search_name.lower() == target_name.lower():
        return True
    
    # 清理目标蛋白名称
    clean_target = clean_protein_name(target_name)
    
    # 检查数字结尾的特殊匹配规则
    if re.search(r'\d+$', search_name):
        # 提取基础名称和数字
        base_match = re.match(r'(.+?)(\d+)$', search_name)
        if base_match:
            base_name = base_match.group(1)
            number = base_match.group(2)
            
            # 构建更严格的正则表达式
            # 匹配模式：基础名称 + 数字 + 非数字字符或字符串结尾
            pattern = rf'{re.escape(base_name)}{number}(?![0-9])(?=\D|$)'
            
            # 使用finditer找到所有可能的匹配位置
            matches = list(re.finditer(pattern, clean_target, re.IGNORECASE))
            
            for match in matches:
                start_pos = match.start()
                end_pos = match.end()
                
                # 检查匹配后的字符
                if end_pos < len(clean_target):
                    next_char = clean_target[end_pos]
                    # 如果下一个字符是数字，则不匹配
                    if next_char.isdigit():
                        continue
                
                # 检查匹配前的字符，确保不是数字的一部分
                if start_pos > 0:
                    prev_char = clean_target[start_pos - 1]
                    # 如果前一个字符是数字，则不匹配
                    if prev_char.isdigit():
                        continue
                
                # 如果通过了所有检查，返回True
                return True
            
            # 如果没有通过任何匹配检查，返回False
            return False
    
    # 普通包含匹配（用于非数字结尾的情况）
    if search_name.lower() in clean_target.lower():
        return True
    
    return False

def search_protein_info(protein_name, species, df1, df2):
    """在两个数据框中搜索蛋白信息，返回合并的表格数据"""
    all_results = []
    
    # 在第一个数据框中搜索
    if not df1.empty and '蛋白名称' in df1.columns:
        found_in_source1 = False
        for idx, row in df1.iterrows():
            # 检查蛋白名称是否匹配
            if matches_protein_pattern(protein_name, row['蛋白名称']):
                # 检查物种条件
                protein_name_str = str(row['蛋白名称']).lower()
                match_species = not species or species == "不指定" or species.lower() in protein_name_str
                
                if match_species:
                    found_in_source1 = True
                    result_row = {
                        '数据来源': 'RND',
                        '蛋白名称': row.get('蛋白名称', 'NA'),
                        'Endotoxin Level': row.get('Endotoxin Level', 'NA'),
                        'Activity': row.get('Activity', 'NA'),
                        'Source': row.get('Source', 'NA'),
                        'N-terminal Sequence': row.get('N-terminal Sequence', 'NA'),
                        'SDS-PAGE': row.get('SDS-PAGE', 'NA'),
                        'Formulation': row.get('Formulation', 'NA'),
                        'Reconstitution': row.get('Reconstitution', 'NA'),
                        'URL': row.get('URL', 'NA')
                    }
                    all_results.append(result_row)
        
        # 如果没有找到，添加NA行
        if not found_in_source1:
            all_results.append({
                '数据来源': 'RND',
                '蛋白名称': 'NA',
                'Endotoxin Level': 'NA',
                'Activity': 'NA',
                'Source': 'NA',
                'N-terminal Sequence': 'NA',
                'SDS-PAGE': 'NA',
                'Formulation': 'NA',
                'Reconstitution': 'NA',
                'URL': 'NA'
            })
    
    # 在第二个数据框中搜索
    if not df2.empty and '蛋白名称' in df2.columns:
        found_in_source2 = False
        for idx, row in df2.iterrows():
            # 检查蛋白名称是否匹配
            if matches_protein_pattern(protein_name, row['蛋白名称']):
                # 检查物种条件
                protein_name_str = str(row['蛋白名称']).lower()
                match_species = not species or species == "不指定" or species.lower() in protein_name_str
                
                if match_species:
                    found_in_source2 = True
                    result_row = {
                        '数据来源': 'biolengend',
                        '蛋白名称': row.get('蛋白名称', 'NA'),
                        'URL': row.get('URL', 'NA'),
                        'Source': row.get('Source', 'NA'),
                        'Molecular Mass': row.get('Molecular Mass', 'NA'),
                        'Formulation': row.get('Formulation', 'NA'),
                        'Endotoxin Level': 'NA',  # biolengend数据源没有这些字段
                        'Activity': 'NA',
                        'N-terminal Sequence': 'NA',
                        'SDS-PAGE': 'NA',
                        'Reconstitution': 'NA'
                    }
                    all_results.append(result_row)
        
        # 如果没有找到，添加NA行
        if not found_in_source2:
            all_results.append({
                '数据来源': 'biolengend',
                '蛋白名称': 'NA',
                'URL': 'NA',
                'Source': 'NA',
                'Molecular Mass': 'NA',
                'Formulation': 'NA',
                'Endotoxin Level': 'NA',
                'Activity': 'NA',
                'N-terminal Sequence': 'NA',
                'SDS-PAGE': 'NA',
                'Reconstitution': 'NA'
            })
    
    return all_results

# --- UniProt 查询 ---
def precise_uniprot_search(protein_name, species):
    """从 UniProt 获取蛋白序列"""
    species_mapping = {
        'human': 'homo sapiens', 
        'mouse': 'mus musculus', 
        'rat': 'rattus norvegicus',
        'bovine': 'bos taurus',
        'porcine': 'sus scrofa'
    }
    protein_mapping = {
        'il-2': 'interleukin-2', 
        'il2': 'interleukin-2', 
        'interleukin 2': 'interleukin-2',
        'tnf': 'tumor necrosis factor',
        'tnf-alpha': 'tumor necrosis factor',
        'tnfa': 'tumor necrosis factor'
    }

    corrected_species = species_mapping.get(species.lower().strip(), species)
    corrected_protein = protein_mapping.get(protein_name.lower().strip(), protein_name)

    url = "https://rest.uniprot.org/uniprotkb/search"
    query = f'(protein_name:"{corrected_protein}" OR gene:"{protein_name}") AND organism_name:"{corrected_species}" AND reviewed:true'
    params = {
        "query": query,
        "format": "json",
        "size": 1,
        "fields": "accession,id,sequence,protein_name,gene_names,organism_name"
    }

    try:
        r = requests.get(url, params=params)
        if r.status_code != 200:
            st.error(f"UniProt 查询失败: {r.status_code} - {r.text}")
            return None
        data = r.json()
        if not data.get("results"):
            st.warning("未在UniProt中找到匹配结果，请检查名称或物种。")
            return None

        result = data["results"][0]
        seq_info = result.get("sequence", {})
        return {
            "id": result.get("primaryAccession", "Unknown"),
            "entry": result.get("uniProtkbId", "Unknown"),
            "protein_name": result.get("proteinDescription", {}).get("recommendedName", {}).get("fullName", {}).get("value", "Unknown"),
            "gene_names": result.get("genes", [{}])[0].get("geneName", {}).get("value", "Unknown"),
            "organism": result.get("organism", {}).get("scientificName", "Unknown"),
            "sequence": seq_info.get("value", ""),
            "length": seq_info.get("length", 0)
        }
    except Exception as e:
        st.error(f"UniProt查询出错: {e}")
        return None

# --- 截短与标签 ---
def parse_truncation(truncation_input, full_sequence):
    if not truncation_input:
        return full_sequence, 1, len(full_sequence)
    try:
        numbers = re.findall(r'\d+', truncation_input)
        if len(numbers) >= 2:
            start, end = int(numbers[0]), int(numbers[1])
            if 1 <= start <= end <= len(full_sequence):
                return full_sequence[start - 1:end], start, end
            else:
                st.error("截短范围超出序列长度")
        else:
            st.error("截短输入格式错误，应如 21-153")
    except Exception as e:
        st.error(f"解析截短时出错: {e}")
    return full_sequence, 1, len(full_sequence)

def add_tag(sequence, tag_option):
    tags = {
        "无标签": "",
        "6his": "HHHHHH",
        "10his": "HHHHHHHHHH",
        "FLAG": "DYKDDDDK",
        "HA": "YPYDVPDYA",
        "Myc": "EQKLISEEDL",
    }
    return tags.get(tag_option, "") + sequence

# --- 计算性质 ---
def calc_properties(seq):
    analysed = ProtParam.ProteinAnalysis(seq)
    mw = analysed.molecular_weight() / 1000
    pI = analysed.isoelectric_point()
    cys = seq.count('C')
    ext_red, ext_ox = analysed.molar_extinction_coefficient()
    return {
        "Cys": cys,
        "pI": round(pI, 2),
        "MW": round(mw, 2),
        "ext_reduced": ext_red,
        "ext_oxidized": ext_ox
    }

def main_app():
    """主应用内容"""
    st.title("🧬 蛋白信息查询系统")
    
    # 添加退出登录按钮在侧边栏
    with st.sidebar:
        st.markdown("---")
        if st.button("🚪 退出登录"):
            st.session_state.password_correct = False
            st.rerun()
    
    st.markdown("---")
    
    # 加载数据
    with st.spinner("正在加载数据..."):
        df1, df2 = load_data()
    
    # 显示数据加载状态
    col1, col2 = st.columns(2)
    with col1:
        st.info(f"RND数据: {len(df1)} 条记录" if not df1.empty else "RND数据: 未找到")
    with col2:
        st.info(f"biolengend数据: {len(df2)} 条记录" if not df2.empty else "biolengend数据: 未找到")
    
    # 输入表单
    st.markdown("### 🔍 蛋白质信息输入")
    
    with st.form("protein_search_form"):
        col1, col2 = st.columns(2)
        
        with col1:
            protein_name = st.text_input(
                "蛋白质名称*:",
                placeholder="例如: IL-2, Granzyme A, TNF-alpha...",
                help="支持模糊匹配，如输入IL-2会匹配IL-2、IL-2R但不匹配IL-20、IL-23"
            )
            
            species = st.selectbox(
                "物种:",
                ["不指定", "Human", "Mouse", "Rat", "Bovine", "Porcine", "Other"]
            )
        
        with col2:
            tag_option = st.selectbox(
                "标签:",
                ["无标签", "6his", "10his", "FLAG", "HA", "Myc"],
                help="用于标记蛋白质的标签"
            )
            
            truncation_input = st.text_input(
                "截短区域:",
                placeholder="例如: 21-153 或 Ala 21 - Thr 153",
                help="蛋白质的截短区域"
            )
        
        # 统一的搜索按钮
        search_button = st.form_submit_button("🔬 查询蛋白信息")
    
    # 搜索规则说明
    with st.expander("💡 搜索规则说明"):
        st.markdown("""
        **匹配规则:**
        - IL-2 → 匹配 IL-2, IL-2R, IL-2 receptor
        - IL-2 → 不匹配 IL-20, IL-21, IL-22, IL-23
        - Granzyme A → 匹配 Recombinant Human Granzyme A (carrier-free)
        - 支持包含匹配和模糊搜索
        
        **搜索条件:**
        - 将同时查询UniProt数据库和部分竞品数据库
        - 标签和截短区域用于理化性质计算
        """)
    
    # 执行搜索
    if search_button:
        if not protein_name:
            st.error("❌ 请输入蛋白质名称")
        else:
            # 第一部分：UniProt理化性质分析
            st.markdown("---")
            st.markdown(f"### 🧪 蛋白理化性质分析: **{protein_name}**")
            
            with st.spinner("正在从 UniProt 获取信息并计算理化性质..."):
                uniprot_result = precise_uniprot_search(protein_name, species if species != "不指定" else "human")
                
                if uniprot_result:
                    full_seq = uniprot_result["sequence"]
                    trunc_seq, start, end = parse_truncation(truncation_input, full_seq)
                    final_seq = add_tag(trunc_seq, tag_option)
                    
                    props = calc_properties(final_seq)
                    
                    # 显示UniProt基本信息
                    col1, col2 = st.columns(2)
                    with col1:
                        st.markdown("**UniProt基本信息:**")
                        st.write(f"**Accession:** {uniprot_result['id']}")
                        st.write(f"**Entry:** {uniprot_result['entry']}")
                        st.write(f"**蛋白名称:** {uniprot_result['protein_name']}")
                        st.write(f"**基因名称:** {uniprot_result['gene_names']}")
                    
                    with col2:
                        st.markdown("**序列信息:**")
                        st.write(f"**物种:** {uniprot_result['organism']}")
                        st.write(f"**全长序列:** {uniprot_result['length']} aa")
                        st.write(f"**截短区域:** {start}-{end}")
                        st.write(f"**标签:** {tag_option if tag_option != '无标签' else '无'}")
                        st.write(f"**最终长度:** {len(final_seq)} aa")
                    
                    # 显示理化性质
                    st.markdown("**理化性质:**")
                    prop_cols = st.columns(5)
                    prop_cols[0].metric("Cys数量", props['Cys'])
                    prop_cols[1].metric("等电点(pI)", props['pI'])
                    prop_cols[2].metric("分子量(kDa)", props['MW'])
                    prop_cols[3].metric(
                         "ε(还原, M⁻¹·cm⁻¹)",
                         f"{props['ext_reduced']/1000:.1f}K",
                         help=f"摩尔消光系数: {props['ext_reduced']:,}"   
                    )
                    prop_cols[4].metric(
                        "ε(氧化, M⁻¹·cm⁻¹)", 
                        f"{props['ext_oxidized']/1000:.1f}K",
                        help=f"摩尔消光系数: {props['ext_oxidized']:,}"   
                    )
                    
                    
                    # 显示序列
                    with st.expander("🧬 查看最终序列"):
                        st.code(final_seq, language="text")
                    
                    # 存储UniProt结果用于下载
                    uniprot_data = {
                        'Accession': uniprot_result['id'],
                        'Entry': uniprot_result['entry'],
                        'Protein Name': uniprot_result['protein_name'],
                        'Gene Names': uniprot_result['gene_names'],
                        'Organism': uniprot_result['organism'],
                        'Full Length': uniprot_result['length'],
                        'Truncation': f"{start}-{end}",
                        'Tag': tag_option,
                        'Final Length': len(final_seq),
                        'Cys Count': props['Cys'],
                        'pI': props['pI'],
                        'Molecular Weight (kDa)': props['MW'],
                        'Extinction Coefficient (Reduced) (M⁻¹·cm⁻¹)': props['ext_reduced'],
                        'Extinction Coefficient (Oxidized) (M⁻¹·cm⁻¹)': props['ext_oxidized'],
                        'Sequence': final_seq
                    }
                else:
                    uniprot_data = None
                    st.warning("⚠️ 无法获取UniProt信息，但将继续搜索本地数据库")
            
            # 第二部分：本地数据库搜索
            st.markdown("---")
            st.markdown(f"### 竞品数据库搜索结果: **{protein_name}**")
            
            with st.spinner(f"正在搜索本地数据库..."):
                db_results = search_protein_info(protein_name, species, df1, df2)
            
            if db_results:
                # 创建DataFrame显示结果
                results_df = pd.DataFrame(db_results)
                
                # 重新排列列的顺序，让数据来源和蛋白名称在前
                column_order = ['数据来源', '蛋白名称', 'Endotoxin Level', 'Activity', 'Source', 
                              'N-terminal Sequence', 'SDS-PAGE', 'Formulation', 'Reconstitution', 
                              'Molecular Mass', 'URL']
                
                # 只保留实际存在的列
                available_columns = [col for col in column_order if col in results_df.columns]
                results_df = results_df[available_columns]
                
                # 显示表格
                st.dataframe(results_df, use_container_width=True)
                
                # 显示找到的记录数量
                found_count = len([r for r in db_results if r['蛋白名称'] != 'NA'])
                st.metric("找到的匹配记录数量", found_count)
                
                # 合并下载功能
                if uniprot_data or found_count > 0:
                    st.markdown("---")
                    st.markdown("### 📥 下载结果")
                    
                    # 创建Excel文件在内存中
                    output = BytesIO()
                    with pd.ExcelWriter(output, engine='openpyxl') as writer:
                        # 如果有UniProt数据，写入第一个sheet
                        if uniprot_data:
                            uniprot_df = pd.DataFrame([uniprot_data])
                            uniprot_df.to_excel(writer, index=False, sheet_name='UniProt理化性质')
                        
                        # 如果有数据库结果，写入第二个sheet
                        if found_count > 0:
                            results_df.to_excel(writer, index=False, sheet_name='竞品数据库')
                        
                        # 如果没有数据，创建一个空的sheet
                        if not uniprot_data and found_count == 0:
                            empty_df = pd.DataFrame({'Message': ['未找到任何数据']})
                            empty_df.to_excel(writer, index=False, sheet_name='无数据')
                    
                    excel_data = output.getvalue()
                    
                    st.download_button(
                        label="📥 下载完整结果为Excel",
                        data=excel_data,
                        file_name=f"蛋白查询_{protein_name}.xlsx",
                        mime="application/vnd.openxmlformats-officedocument.spreadsheetml.sheet",
                        help="包含UniProt理化性质分析和数据库搜索的完整结果"
                    )
            else:
                st.error("❌ 未在数据库中找到匹配记录")

def main():
    """主函数"""
    # 检查密码
    if not check_password():
        return
    
    # 显示主应用
    main_app()

if __name__ == "__main__":
    main()