#!/bin/bash
# 模擬鍵盤輸入：每隔一小段時間送出一行給程式，並把這一行顯示在畫面上
# 用法: ./feed.sh 輸入檔 | ./程式
sleep 1
while IFS= read -r line; do
  printf '%s\n' "$line" > /dev/tty
  printf '%s\n' "$line"
  sleep 0.6
done < "$1"
